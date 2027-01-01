# 11月2日笔记：表观发散度、泛函导数与 Schwinger–Dyson 方程

2026 年 11 月 2 日课堂笔记，覆盖原稿 12 页。保留高点顶角、发散计数、全阶展开和路径积分恒等式的主要计算；补充表观发散度的含义、泛函导数的连续变量与量纲解释，以及作用量变分到 Euler–Lagrange 方程的完整步骤。统一采用 $`i\epsilon`$，其中 $`\epsilon\to0^+`$；时间排序写作 $`\mathrm T`$，散射因子写作 $`\mathcal T`$。

## 1. 约定与高点 1PI 顶角

度规为 $`\eta=\operatorname{diag}(-,+,\ldots,+)`$，因此 $`k^2=-(k^0)^2+\mathbf k^2`$。一般标量理论为

```math
\mathcal L=-\frac12\partial_\mu\phi\partial^\mu\phi-\frac12m^2\phi^2 +\sum_{n\ge3}\frac{g_n}{n!}\phi^n.
```

在 $`d`$ 维时空，工程质量量纲为

```math
[\phi]=\frac{d-2}2,\qquad [g_n]=d-\frac n2(d-2).
```

用 $`V_n(k_1,\ldots,k_n)`$ 表示截肢的 $`n`$ 点 1PI 顶角，所有动量流入，满足 $`\sum_i k_i=0`$。1PI 指切断任意一条内部线都不能把图分成两块；外部传播子已去掉，整体动量守恒 δ 函数也已抽出。

本文采用三点树级 $`V_3=g`$ 的约定，即图的完整顶角因子为 $`iV_n`$。自由传播子沿用

```math
\widehat\Delta_0(k)=\frac1{k^2+m^2-i\epsilon}, \qquad \Delta(x)=\int\frac{-i\,d^dk}{(2\pi)^d}e^{ikx}\widehat\Delta(k).
```

### 1.1 三点与四点函数的最低阶

六维纯 $`\phi^3`$ 理论中，三点顶角为树级三叉顶点加一圈三角形，故 $`V_3=g+O(g^3)`$，下一级为 $`O(g^5)`$。

四点 **1PI 顶角** 没有树级图：两个三次顶点之间的一条交换线切断后会断开，所以树级交换图属于四点连通函数，却不属于 $`V_4`$。最低阶 $`V_4`$ 是一圈盒图，为 $`O(g^4)`$，下一阶为 $`O(g^6)`$。

固定四个外腿标号，盒图按反向与循环等价后有三种排列，可选为环向顺序

```math
(1,2,3,4),\qquad(1,3,2,4),\qquad(1,2,4,3).
```

三者分别代表不同的外腿相对位置，不是三种不同的无标号盒子拓扑。每个固定标号盒图的对称因子为 1。

四个固定外腿的三种盒图排列 

![图 74](./images/fig074.png)

### 1.2 四点盒图的积分及有限结果

选一项的环动量依次为 $`\ell,\ell+k_2,\ell+k_2+k_3,\ell-k_1`$，利用 $`\sum_i k_i=0`$，

```math
\begin{aligned} V_4={}&g^4\int\frac{-i\,d^6\ell}{(2\pi)^6} \widehat\Delta_0(\ell)\widehat\Delta_0(\ell+k_2) \widehat\Delta_0(\ell+k_2+k_3)\widehat\Delta_0(\ell-k_1)\\ &+\text{另外两种外腿排列}+O(g^6). \end{aligned}
```

Wick 转动并合并分母，定义

```math
\int dF_4=3!\int_0^1\prod_{a=1}^4dx_a\,\delta\!\left(\sum_ax_a-1\right),
```

以及四条线的偏移动量 $`r_a`$。配方后的质量参数是

```math
D=m^2+\sum_{a<b}x_ax_b(r_a-r_b)^2.
```

Euclidean 六维积分满足

```math
\int\frac{d^6q}{(2\pi)^6}\frac1{(q^2+D)^4} =\frac1{6(4\pi)^3D}.
```

所以

```math
V_4=\frac{g^4}{6(4\pi)^3}\int dF_4 \left(\frac1{D_{1234}}+\frac1{D_{1324}}+\frac1{D_{1243}}\right)+O(g^6).
```

这些参数定义于 Euclidean 区域，物理动量结果通过一致的 $`i\epsilon`$ 处方延拓。在有质量且非奇异的外动量处，一圈盒积分 UV 有限。

## 2. 表观发散度的定义与直接计算

### 2.1 什么是“表观”

表观发散度（superficial degree of divergence）是把所有独立圈动量同时放大时，积分测度与被积函数的总大动量幂次。它描述 UV 幂次计数，不是积分的实际数值。

统一使用以下图论记号：$`N_0`$ 为顶点数（包括外部端点），$`N_1`$ 为边数（包括外腿），$`N_2`$ 为独立圈数，$`N_3`$ 为连通块数。另用 $`E`$ 表示外腿数，因此内部传播子数为 $`N_1-E`$。

对没有导数相互作用的标量图，每个独立圈积分贡献 $`d`$ 次动量，每条内部传播子贡献 $`-2`$ 次动量，故

```math
\boxed{\omega=dN_2-2(N_1-E).}
```

本文用 $`\omega`$ 表示原稿的发散度 $`D`$，避免与 Feynman 参数分母 $`D`$ 混淆。若各顶点含 $`r_v`$ 个能贡献内部动量的导数，朴素计数推广为 $`\omega=dN_2-2(N_1-E)+\sum_vr_v`$。

可把大动量区域想成总的 $`dN_2`$ 维径向变量 $`R`$，整体径向积分的幂次为

```math
\int^\Lambda dR\,R^{\omega-1}.
```

因此 $`\omega>0`$ 表观上按 $`\Lambda^\omega`$ 发散；$`\omega=0`$ 为对数发散；$`\omega<0`$ 表示同时放大的整体 UV 区域收敛。

### 2.2 六维的例子

以下均为连通的三次理论图，$`N_3=1`$：

- 一圈三角形：$`E=3`$，$`(N_0,N_1,N_2,N_3)=(6,6,1,1)`$，内线 $`6-3=3`$ 条，$`\omega=6-2\times3=0`$。

- 一圈鱼形自能：$`E=2`$，$`(N_0,N_1,N_2,N_3)=(4,4,1,1)`$，内线 2 条，$`\omega=6-4=2`$。

- 一圈盒图：$`E=4`$，$`(N_0,N_1,N_2,N_3)=(8,8,1,1)`$，内线 4 条，$`\omega=6-8=-2`$。

- 原稿的两圈自能图：$`E=2`$，$`(N_0,N_1,N_2,N_3)=(6,7,2,1)`$，内线 5 条，$`\omega=12-10=2`$。

- 原稿的两圈四点图：$`E=4`$，$`(N_0,N_1,N_2,N_3)=(10,11,2,1)`$，内线 7 条，$`\omega=12-14=-2`$。

外腿已截肢，不参与圈动量的 UV 衰减计数；计入图论边数不等于计入内部传播子数。

### 2.3 为什么负发散度仍可能需要重整化

“所有圈动量同时变大”只是积分区域的一种极限。若某个真子图的圈动量变大而其余保持有限，该子图仍可能发散。例如四点图上插入一个自能子图，整图可以仍有 $`\omega=-2`$，但自能子图有 $`\omega=2`$。

因此不能从整图 $`\omega<0`$ 推出未减除积分完全有限。需检查发散子图并作子图减除；无质量理论还需另行处理红外发散。反过来，$`\omega\ge0`$ 也不保证实际一定发散，奇偶性、对称性和图之间的抵消可能降低实际发散。

## 3. 用图的拓扑关系推导一般公式

令 $`E`$ 为外腿数，$`V_n`$ 为 $`n`$ 次顶点数，$`V=\sum_nV_n`$。注意这里顶点数 $`V_n`$ 与前面的顶角函数 $`V_n(k_1,\ldots)`$ 同字母但不同含义。

每个外部端点的度数为 1，每个 $`n`$ 次相互作用顶点的度数为 $`n`$。由顶点计数及握手定理，

```math
N_0=E+\sum_nV_n,\qquad 2N_1=E+\sum_n nV_n.
```

独立圈数满足 Euler 关系

```math
\boxed{N_0-N_1+N_2-N_3=0.}
```

直观上，每个连通块先选一棵生成树：$`N_0`$ 个顶点、$`N_3`$ 个块共需 $`N_0-N_3`$ 条树边。其余每加一条边就增加一个独立圈，所以 $`N_2=N_1-(N_0-N_3)`$。因此

```math
N_1-E=\frac12\sum_n nV_n-\frac E2,
```

```math
N_2=N_3-\frac E2+\sum_n\frac{n-2}{2}V_n.
```

代入表观发散度，有一般的计数恒等式

```math
\omega=dN_3-\frac E2(d-2)-\sum_nV_n[g_n].
```

本节后续讨论连通图，取 $`N_3=1`$，得到

```math
\begin{aligned} \omega&=dN_2-2(N_1-E)\\ &=d-\frac E2(d-2)+\sum_nV_n\left[\frac n2(d-2)-d\right]\\ &=d-\frac E2(d-2)-\sum_nV_n[g_n]. \end{aligned}
```

故

```math
\boxed{\omega=[g_E]-\sum_nV_n[g_n],\qquad[g_E]\equiv d-\frac E2(d-2).}
```

$`[g_E]`$ 在这里是形式上的 $`E`$ 腿局域算符系数量纲，即使原始 Lagrangian 没有 $`\phi^E`$ 项，也可使用这个计数符号。

## 4. 重整化与时空维数

六维纯三次理论 $`[g_3]=0`$，所以

```math
\boxed{\omega=6-2E,}
```

与顶点数、圈数无关。两点函数表观二次发散，三点对数发散，四点及更高点整体表观收敛。完整反项讨论还包括一点函数与真空项；不能只看 $`E=2,3`$ 就把它们忽略。

若所有相互作用的 $`[g_n]\ge0`$，增加顶点数不会增加 $`\omega`$，通常只有有限种局域反项类型，称为幂次可重整化。若有 $`[g_n]<0`$，增加该类顶点会使发散度升高，通常需要无限多种高维算符；这类理论仍可作为低能有效场论使用。

对固定 $`n\ge3`$，

```math
[g_n]=d\left(1-\frac n2\right)+n.
```

提高 $`d`$ 会降低耦合量纲，恶化朴素 UV 计数。原稿据此指出，可重整化性质依赖时空维数、场的种类与自旋，以及规范对称性等约束。但不能把这一幂次计数直接当作证明真实时空维数的定理。

## 5. 全阶传播子、精确顶角与骨架组织

### 5.1 精确传播子和留数

沿用上节课，

```math
\widehat\Delta(k)=\frac1{k^2+\omega_0^2-i\epsilon-\Pi(k^2)} \underset{k^2\to-m^2}{=}\frac\zeta{k^2+m^2-i\epsilon}+O(1).
```

$`\omega_0`$ 是所用 Lagrangian 的质量参数，$`m`$ 是物理极点质量；$`\zeta`$ 为极点留数。未选择单位留数归一化时必须保留它。

### 5.2 环修正已经包含在精确对象内部

参照老师笔记第 41—42 页，**双线表示精确传播子，灰色星形表示精确 1PI 顶角**；细单线与普通交点用于未穿衣的微扰图。动量箭头放在线的中段。这里箭头表示选定的动量流向，并非实标量粒子的电荷流向。

精确传播子、精确顶角及三点顶角的微扰展开 

![图 75](./images/fig075.png)

双线已经包含全部自能插入，星形已经包含相应腿数的全部 1PI 顶角修正。图中三点星形展开的省略号包括高阶图及所用重整化方案中的反项。星形的五个尖角只是图形标识，实际顶角的腿数由接出的线数决定。

精确连通函数可以由精确 1PI 顶角与精确传播子组成的树连接重建。这里“树”是这些整体对象之间的连接图；每个精确对象内部仍包含任意圈数，不能误解为只保留通常的树级微扰。

需要区分：一般所谓骨架展开常指使用穿衣传播子、排除重复插入的图展开；若把所有精确 1PI 顶角都当作独立积木，连通函数与它们的关系则是树连接恒等式。不能在精确顶角之外再次任意加入已包含的同一 1PI 圈图，否则重复计数。

### 5.3 精确四点散射因子

对 $`k_1+k_2=k'_1+k'_2`$，所有顶角动量均流入。令 $`q=k_1+k_2`$，则

```math
\begin{aligned} \mathcal T_{fi}=\zeta^2\Big[&V_4(k_1,k_2,-k'_1,-k'_2)\\ &+V_3(k_1,k_2,-q)\widehat\Delta(q)V_3(q,-k'_1,-k'_2)\\ &+\text{另外两个交换道}\Big]. \end{aligned}
```

另外两个交换动量可取 $`k_1-k'_1`$、$`k_1-k'_2`$。每个交换道都使用精确 $`V_3`$ 和精确传播子；$`V_4`$ 包含所有四点 1PI 修正。

外部四条腿的 LSZ 总体给出 $`\zeta^2`$。单位留数方案取 $`\zeta=1`$。

### 5.4 场重标度检查

若 $`\phi\to c\phi`$，则

```math
\widehat\Delta\to c^2\widehat\Delta,\qquad \zeta\to c^2\zeta,\qquad V_n\to c^{-n}V_n.
```

三点连通函数由三条外传播子连接 $`V_3`$：$`c^3=c^6c^{-3}`$；四点接触贡献为 $`c^4=c^8c^{-4}`$。四点交换贡献则有五条传播子和两个三点顶角，给出 $`c^{10}c^{-6}=c^4`$。

因此上式中 $`\zeta^2V_4`$ 及 $`\zeta^2V_3\widehat\Delta V_3`$ 都不随场的整体归一化改变，符合物理散射因子不应依赖任意场重标度的要求。

## 6. 泛函导数与普通导数的区别

### 6.1 从有限多个变量到整条函数

普通多元函数 $`F(q_1,\ldots,q_N)`$ 的一阶变化为

```math
\delta F=\sum_i\frac{\partial F}{\partial q_i}\delta q_i.
```

泛函 $`F[\phi]`$ 的输入是一整套函数值 $`\{\phi(x)\}`$。连续标签 $`x`$ 替代离散指标，定义

```math
F[\phi+\eta]-F[\phi] =\int d^dx\,\frac{\delta F}{\delta\phi(x)}\eta(x)+O(\eta^2).
```

所以 $`\delta F/\delta\phi(x)`$ 是一阶变化相对于时空体积的局部系数，通常依然依赖整个背景场。不能简单理解成不带积分的“对一个数 $`\phi`$ 求导”。

严格的方向导数定义是

```math
\left.\frac{d}{d\lambda}F[\phi+\lambda\eta]\right|_{\lambda=0} =\int d^dx\,\frac{\delta F}{\delta\phi(x)}\eta(x).
```

### 6.2 连续变量版的 Kronecker δ

普通变量有 $`\partial q_j/\partial q_i=\delta_{ij}`$；场变量则有

```math
\boxed{\frac{\delta\phi_b(y)}{\delta\phi_a(x)}=\delta_{ab}\delta^{(d)}(y-x).}
```

因为积分核必须满足 $`\eta_b(y)=\sum_a\int d^dx\,\delta_{ab}\delta^{(d)}(y-x)\eta_a(x)`$。

例如

```math
F[\phi]=\int d^dy\,J(y)\phi(y) \quad\Longrightarrow\quad\frac{\delta F}{\delta\phi(x)}=J(x),
```

```math
F[\phi]=\int d^dy\,\frac\lambda{n!}\phi(y)^n \quad\Longrightarrow\quad\frac{\delta F}{\delta\phi(x)}=\frac\lambda{(n-1)!}\phi(x)^{n-1}.
```

对含梯度的泛函，还要分部积分，不能只对显式出现的 $`\phi`$ 求偏导。

### 6.3 离散化为何出现体积因子

把时空分为体积为 $`a^d`$ 的格点，$`F\simeq\sum_i a^d f_i`$。比较

```math
\delta F=\sum_i\frac{\partial F}{\partial\phi_i}\delta\phi_i \simeq\sum_i a^d\frac{\delta F}{\delta\phi(x_i)}\delta\phi_i,
```

可见

```math
\frac{\delta F}{\delta\phi(x_i)}\simeq\frac1{a^d}\frac{\partial F}{\partial\phi_i}.
```

泛函导数与离散偏导之间相差一个体积权重，这也解释了 Dirac δ 函数以及量纲差异。

### 6.4 从量纲看二者区别

方括号表示质量量纲，$`[d^dx]=-d`$。由变分定义得

```math
\boxed{\left[\frac{\delta F}{\delta\phi(x)}\right]=[F]+d-[\phi].}
```

相比之下，对一个普通变量 $`q`$ 的导数满足 $`[\partial F/\partial q]=[F]-[q]`$；泛函导数多出的 $`d`$ 正来自连续体积积分。

由于 $`[S]=0`$，

```math
\left[\frac{\delta S}{\delta\phi(x)}\right] =d-\frac{d-2}2=\frac{d+2}2.
```

四维中它等于 3，六维中等于 4。$`\Box\phi`$、$`m^2\phi`$、$`g\phi^2`$ 在各自理论中都具有相同量纲，提供直接检查。

另一个检查是 $`[\delta^{(d)}(x-y)]=d`$，因此 $`\delta\phi(y)/\delta\phi(x)`$ 的量纲确实是 $`d`$，不是零。

## 7. 从作用量变分到 Euler–Lagrange 方程

### 7.1 多场作用量的一阶变化

设

```math
S[\phi]=\int_\Omega d^dx\,\mathcal L(\phi_a,\partial_\mu\phi_a,x).
```

取 $`\phi_a\to\phi_a+\eta_a`$，因为 $`\delta(\partial_\mu\phi_a)=\partial_\mu\eta_a`$，

```math
\delta S=\sum_a\int_\Omega d^dx\left[ \frac{\partial\mathcal L}{\partial\phi_a}\eta_a +\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\partial_\mu\eta_a\right].
```

这里的 $`\partial\mathcal L/\partial\phi_a`$ 是对局域函数的普通偏导，形式上把 $`\phi_a`$ 和 $`\partial_\mu\phi_a`$ 视为独立自变量。

### 7.2 乘积法则与边界项

利用

```math
A_a^\mu\partial_\mu\eta_a =\partial_\mu(A_a^\mu\eta_a)-(\partial_\mu A_a^\mu)\eta_a, \qquad A_a^\mu=\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)},
```

并用散度定理，得到

```math
\begin{aligned} \delta S={}&\sum_a\int_\Omega d^dx\left[ \frac{\partial\mathcal L}{\partial\phi_a} -\partial_\mu\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\right]\eta_a\\ &+\sum_a\int_{\partial\Omega}d\Sigma_\mu\, \frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\eta_a. \end{aligned}
```

若变分在边界消失，或取紧支撑的 $`\eta_a`$，边界项为零。对照泛函导数的定义：

```math
\boxed{\frac{\delta S}{\delta\phi_a(x)} =\frac{\partial\mathcal L}{\partial\phi_a} -\partial_\mu\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}.}
```

这个等式给出任意场构型处的作用量梯度，还没有施加运动方程。

### 7.3 任意变分与经典驻定作用量

经典轨迹要求对所有允许的独立 $`\eta_a`$ 都有 $`\delta S=0`$。由变分法基本引理，每个局部系数都必须为零：

```math
\boxed{\frac{\partial\mathcal L}{\partial\phi_a} -\partial_\mu\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}=0.}
```

这才是 Euler–Lagrange 方程。驻定不一定是最小值。若边界变分不固定，还需相应的边界条件或边界作用量，不能直接删掉边界项。

### 7.4 标量场例子

对

```math
\mathcal L=-\frac12\partial_\mu\phi\partial^\mu\phi-\frac12m^2\phi^2+\frac g6\phi^3,
```

有

```math
\frac{\partial\mathcal L}{\partial\phi}=-m^2\phi+\frac g2\phi^2, \qquad\frac{\partial\mathcal L}{\partial(\partial_\mu\phi)}=-\partial^\mu\phi.
```

故

```math
\frac{\delta S}{\delta\phi}=(\Box-m^2)\phi+\frac g2\phi^2, \qquad \Box=\partial_\mu\partial^\mu.
```

经典方程是上述表达式等于零。自由极限 $`g=0`$ 得 $`(\Box-m^2)\phi=0`$，与当前度规下的 Klein–Gordon 方程一致。

## 8. 路径积分平移与 Schwinger–Dyson 恒等式

### 8.1 换元不等于要求作用量不变

考虑 $`N`$ 种标量场，令 $`\eta_a(x)`$ 为与场无关的任意无穷小函数，作积分变量平移 $`\phi_a\to\phi_a+\eta_a`$。形式上平移的 Jacobian 为 1，所以 $`\mathcal D(\phi+\eta)=\mathcal D\phi`$。

把 $`n`$ 个场直接插入路径积分，变量替换给出

```math
\begin{aligned} &\int\mathcal D\phi\,e^{iS[\phi]} \phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\\ &=\int\mathcal D\phi\,e^{iS[\phi+\eta]} \big[\phi_{a_1}(x_1)+\eta_{a_1}(x_1)\big]\cdots \big[\phi_{a_n}(x_n)+\eta_{a_n}(x_n)\big]. \end{aligned}
```

这不要求 $`S[\phi+\eta]=S[\phi]`$。作用量和插入算符的变化在积分中相互补偿，才产生 Schwinger–Dyson 方程。原稿第 10 页若读作“要求作用量对任意 $`\eta`$ 不变”，应改正为“积分在换元下不变”。

### 8.2 一阶展开

引入实参数 $`\lambda`$，作 $`\phi_a\to\phi_a+\lambda\eta_a`$。下面直接写出每个场，不用抽象的插入算符代号。$`\eta_a`$ 与场无关，可任意取为紧支撑测试函数；$`O(\lambda^2)`$ 仅表示二阶及更高阶余项。

**第一步：展开作用量与指数。** 由泛函导数的定义，

```math
S[\phi+\lambda\eta] =S[\phi]+\lambda\sum_a\int d^dx\, \frac{\delta S}{\delta\phi_a(x)}\eta_a(x)+O(\lambda^2).
```

再用 $`e^u=1+u+O(u^2)`$，

```math
\begin{aligned} e^{iS[\phi+\lambda\eta]} &=e^{iS[\phi]}\exp\!\left[ i\lambda\sum_a\int d^dx\, \frac{\delta S}{\delta\phi_a(x)}\eta_a(x)+O(\lambda^2)\right]\\ &=e^{iS[\phi]}\left[1+i\lambda\sum_a\int d^dx\, \frac{\delta S}{\delta\phi_a(x)}\eta_a(x)\right]+O(\lambda^2). \end{aligned}
```

**第二步：逐项展开场乘积。** 每次只选一个括号中的 $`\lambda\eta`$，其余括号都选 $`\phi`$，得到

```math
\begin{aligned} &\big[\phi_{a_1}(x_1)+\lambda\eta_{a_1}(x_1)\big]\cdots \big[\phi_{a_n}(x_n)+\lambda\eta_{a_n}(x_n)\big]\\ &=\phi_{a_1}(x_1)\phi_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\\ &\quad+\lambda\eta_{a_1}(x_1)\phi_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\\ &\quad+\lambda\phi_{a_1}(x_1)\eta_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\\ &\quad+\cdots\\ &\quad+\lambda\phi_{a_1}(x_1)\cdots\phi_{a_{n-1}}(x_{n-1})\eta_{a_n}(x_n) +O(\lambda^2). \end{aligned}
```

例如三个场时，连二阶和三阶项也可以全部列出：

```math
\begin{aligned} &[\phi_{a_1}(x_1)+\lambda\eta_{a_1}(x_1)] [\phi_{a_2}(x_2)+\lambda\eta_{a_2}(x_2)] [\phi_{a_3}(x_3)+\lambda\eta_{a_3}(x_3)]\\ &=\phi_{a_1}(x_1)\phi_{a_2}(x_2)\phi_{a_3}(x_3)\\ &\quad+\lambda\big[ \eta_{a_1}(x_1)\phi_{a_2}(x_2)\phi_{a_3}(x_3) +\phi_{a_1}(x_1)\eta_{a_2}(x_2)\phi_{a_3}(x_3)\\ &\hspace{5em}+\phi_{a_1}(x_1)\phi_{a_2}(x_2)\eta_{a_3}(x_3)\big]\\ &\quad+\lambda^2\big[ \eta_{a_1}(x_1)\eta_{a_2}(x_2)\phi_{a_3}(x_3) +\eta_{a_1}(x_1)\phi_{a_2}(x_2)\eta_{a_3}(x_3)\\ &\hspace{5em}+\phi_{a_1}(x_1)\eta_{a_2}(x_2)\eta_{a_3}(x_3)\big]\\ &\quad+\lambda^3\eta_{a_1}(x_1)\eta_{a_2}(x_2)\eta_{a_3}(x_3). \end{aligned}
```

因此一阶项中没有 $`1/n!`$；每个带标号的位置各贡献一次。若两个位置相同，就出现相应的整数倍，例如 $`[\phi(y)+\lambda\eta(y)]^2=\phi(y)^2+2\lambda\phi(y)\eta(y)+\lambda^2\eta(y)^2`$。

**第三步：把指数与场乘积相乘。** 一阶贡献有两类：“指数的一阶项乘场乘积的零阶项”，以及“指数的零阶项乘场乘积的一阶项”。将它们全部写出，

```math
\begin{aligned} &e^{iS[\phi+\lambda\eta]} \prod_{j=1}^n[\phi_{a_j}(x_j)+\lambda\eta_{a_j}(x_j)]\\ &=e^{iS[\phi]}\phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\\ &\quad+i\lambda e^{iS[\phi]}\sum_a\int d^dx\, \eta_a(x)\frac{\delta S}{\delta\phi_a(x)} \phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\\ &\quad+\lambda e^{iS[\phi]} \eta_{a_1}(x_1)\phi_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\\ &\quad+\lambda e^{iS[\phi]} \phi_{a_1}(x_1)\eta_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\\ &\quad+\cdots\\ &\quad+\lambda e^{iS[\phi]} \phi_{a_1}(x_1)\cdots\phi_{a_{n-1}}(x_{n-1})\eta_{a_n}(x_n) +O(\lambda^2). \end{aligned}
```

两种一阶项彼此相乘带有 $`\lambda^2`$，因此不进入一阶结果。代入换元恒等式，两边的零阶项完全抵消，再对 $`\lambda`$ 求导并令 $`\lambda=0`$：

```math
\begin{aligned} 0=\int\mathcal D\phi\,e^{iS[\phi]}\Bigg[& i\sum_a\int d^dx\,\eta_a(x) \frac{\delta S}{\delta\phi_a(x)}\phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\\ &+\eta_{a_1}(x_1)\phi_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\\ &+\phi_{a_1}(x_1)\eta_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\\ &+\cdots+\phi_{a_1}(x_1)\cdots\phi_{a_{n-1}}(x_{n-1})\eta_{a_n}(x_n) \Bigg]. \end{aligned}
```

**第四步：把每个 **$`\eta_{a_j}(x_j)`$** 都改成同一个时空积分。** 例如前两项分别用

```math
\begin{aligned} \eta_{a_1}(x_1)&=\sum_a\int d^dx\,\eta_a(x) \delta_{aa_1}\delta^{(d)}(x-x_1),\\ \eta_{a_2}(x_2)&=\sum_a\int d^dx\,\eta_a(x) \delta_{aa_2}\delta^{(d)}(x-x_2). \end{aligned}
```

对其余项作同样替换，即可提出共同因子：

```math
\begin{aligned} 0=\sum_a\int d^dx\,\eta_a(x) \int\mathcal D\phi\,e^{iS[\phi]}\Bigg[& i\frac{\delta S}{\delta\phi_a(x)}\phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\\ &+\delta_{aa_1}\delta^{(d)}(x-x_1) \phi_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\\ &+\delta_{aa_2}\delta^{(d)}(x-x_2) \phi_{a_1}(x_1)\phi_{a_3}(x_3)\cdots\phi_{a_n}(x_n)\\ &+\cdots\\ &+\delta_{aa_n}\delta^{(d)}(x-x_n) \phi_{a_1}(x_1)\cdots\phi_{a_{n-1}}(x_{n-1})\Bigg]. \end{aligned}
```

$`\eta_a(x)`$ 可以独立任取，所以它前面的系数在分布意义下为零。**这里系数包括整个路径积分，不能令方括号在每个场构型下都为零。**

**第五步：除以 **$`Z_0=\int\mathcal D\phi\,e^{iS[\phi]}`$**，写成时间排序真空关联函数。** 真空边界条件及 $`i\epsilon`$ 处方隐含在积分中，得到

```math
\begin{aligned} &i\left\langle\mathrm T\left\{ \frac{\delta S}{\delta\phi_a(x)} \phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\right\}\right\rangle\\ &=-\delta_{aa_1}\delta^{(d)}(x-x_1) \left\langle\mathrm T\{\phi_{a_2}(x_2)\cdots\phi_{a_n}(x_n)\}\right\rangle\\ &\quad-\delta_{aa_2}\delta^{(d)}(x-x_2) \left\langle\mathrm T\{\phi_{a_1}(x_1)\phi_{a_3}(x_3)\cdots\phi_{a_n}(x_n)\}\right\rangle\\ &\quad-\cdots\\ &\quad-\delta_{aa_n}\delta^{(d)}(x-x_n) \left\langle\mathrm T\{\phi_{a_1}(x_1)\cdots\phi_{a_{n-1}}(x_{n-1})\}\right\rangle. \end{aligned}
```

这就是逐项展开的 Schwinger–Dyson 方程。每一个接触项都“去掉”恰好被变分作用到的那个场，同时留下与该位置对应的 δ 函数。

### 8.3 与 Ward–Takahashi 恒等式的关系

本次原稿标题同时提到 Ward–Takahashi 恒等式，但实际展开的是场变量平移产生的 Schwinger–Dyson 恒等式。对称变换的换元可导出 Ward 类恒等式；若变换依赖场、改变测度或产生异常，还须包含相应 Jacobian，不能把平移时的单位 Jacobian 无条件推广。

### 8.4 经典 Euler–Lagrange 表达式如何进入量子方程

第 7 节已得到

```math
\frac{\delta S}{\delta\phi_a(x)} =\frac{\partial\mathcal L}{\partial\phi_a} -\partial_\mu\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}.
```

**Schwinger–Dyson 方程中插入的，正是经典 Euler–Lagrange 方程的左端。** 经典理论要求这个表达式在经典解上为零；量子理论则对所有场构型积分，得到它与其他场的关联函数关系，并在插入点产生接触项。这里使用的是定义路径积分的作用量；若用重整化变量书写，须把反项和复合算符的定义一并处理。

以三次标量理论为例，直接代入得到

```math
\begin{aligned} &(\Box_x-m^2) \left\langle\mathrm T\{\phi(x)\phi(x_1)\cdots\phi(x_n)\}\right\rangle\\ &\quad+\frac g2\left\langle\mathrm T\{\phi(x)^2\phi(x_1)\cdots\phi(x_n)\}\right\rangle\\ &=i\sum_{j=1}^n\delta^{(d)}(x-x_j) \left\langle\mathrm T\left\{\prod_{r\ne j}\phi(x_r)\right\}\right\rangle. \end{aligned}
```

此处是由路径积分定义、把微分算符作用在整个关联函数上的分布恒等式；不能先把算符运动方程设为零，再忽略微分穿过时间排序产生的项。非线性项使不同阶关联函数相耦合：上式同时含有 $`n+1`$ 个场和 $`n+2`$ 个场，故形成一套方程层级。

恢复 $`\hbar`$ 后，右侧为 $`i\hbar\sum_j\delta^{(d)}(x-x_j)\langle\cdots\rangle`$。在适当的经典极限中，接触项按 $`\hbar`$ 消失，且主导构型满足驻定作用量条件。另一方面，即使没有外部插入，$`\langle\phi^2\rangle`$ 也一般不等于 $`\langle\phi\rangle^2`$；把平均场直接代入经典非线性方程仍会遗漏量子涨落。

### 8.5 接触项的物理意义：局域响应与传播子的点源

**局域响应。** 在 $`x`$ 处改变场，只有位于同一个时空点、且场种类相同的插入会直接改变：

```math
\frac{\delta\phi_{a_j}(x_j)}{\delta\phi_a(x)} =\delta_{aa_j}\delta^{(d)}(x-x_j).
```

所以接触项支撑在 $`x=x_j`$，表示场方程插入与观测插入相遇时的局域贡献。它不是在两个不同位置之间传播的额外相互作用，也不必来自 Lagrangian 中另加的接触顶点。即使自由理论也存在接触项。

**传播子的点源。** 最简单的例子是自由二点函数：

```math
(\Box_x-m^2)\Delta_0(x-y)=i\delta^{(d)}(x-y).
```

当 $`x\ne y`$ 时，传播子满足齐次 Klein–Gordon 方程；在 $`x=y`$ 时，δ 函数给出点源，使传播子成为微分算符的 Green 函数，并固定其归一化。时间排序二点函数本身不是延迟响应函数，但这个点源结构同样说明它如何作为传播核反演动能算符；具体边界条件由 Feynman 的 $`i\epsilon`$ 处方选择。

**时间排序为什么会产生它。** 对规范归一化的自由实标量场，$`\pi=\partial_0\phi`$，有

```math
[\phi(t,\mathbf x),\pi(t,\mathbf y)] =i\delta^{(d-1)}(\mathbf x-\mathbf y).
```

时间排序的定义是

```math
\begin{aligned} \mathrm T\{\phi(x)\phi(y)\} &=\theta(x^0-y^0)\phi(x)\phi(y)\\ &\quad+\theta(y^0-x^0)\phi(y)\phi(x). \end{aligned}
```

第一次对 $`x^0`$ 求导产生的 δ 项正比于等时 $`[\phi(x),\phi(y)]=0`$。第二次求导则产生

```math
\begin{aligned} \partial_{x^0}^2\mathrm T\{\phi(x)\phi(y)\} &=\mathrm T\{\partial_{x^0}^2\phi(x)\,\phi(y)\}\\ &\quad+\delta(x^0-y^0)[\partial_0\phi(x),\phi(y)]\\ &=\mathrm T\{\partial_{x^0}^2\phi(x)\,\phi(y)\} -i\delta^{(d)}(x-y). \end{aligned}
```

当前度规下 $`\Box=-\partial_0^2+\nabla^2`$，因此

```math
\begin{aligned} (\Box_x-m^2)\Delta_0(x-y) &=\left\langle\mathrm T\{[(\Box_x-m^2)\phi(x)]\phi(y)\}\right\rangle +i\delta^{(d)}(x-y)\\ &=i\delta^{(d)}(x-y). \end{aligned}
```

最后一步才使用自由场的算符运动方程。这说明：微分算符作用于完整时间排序乘积，与先作用于其中一个场再做时间排序，相差接触项。它记录了等时正则对易关系，保证量子关联函数满足正确的 Green 函数方程。相互作用理论中，复合算符与重合点仍须一致地正则化和重整化。

## 9. 用三次理论检验 Schwinger–Dyson 方程

原稿最后一页回到四维三次标量理论，使用 Lagrangian 参数 $`\omega_0`$：

```math
\frac{\delta S}{\delta\phi(x)}=(\Box_x-\omega_0^2)\phi(x)+\frac g2\phi(x)^2.
```

### 9.1 没有外部插入

取 $`n=0`$，

```math
\left\langle(\Box-\omega_0^2)\phi(x)+\frac g2\phi(x)^2\right\rangle=0.
```

这不是简单地把经典方程中的 $`\phi`$ 替换成 $`\langle\phi\rangle`$，因为一般 $`\langle\phi^2\rangle\ne\langle\phi\rangle^2`$。

### 9.2 一个外部插入与接触项

插入一个场 $`\phi(y)`$，

```math
i\left\langle\mathrm T\left\{\left[(\Box_x-\omega_0^2)\phi(x) +\frac g2\phi(x)^2\right]\phi(y)\right\}\right\rangle +\delta^{(4)}(x-y)=0.
```

整理为

```math
\boxed{ i(\omega_0^2-\Box_x)\langle\mathrm T\phi(x)\phi(y)\rangle -\frac{ig}{2}\langle\mathrm T\phi(x)^2\phi(y)\rangle =\delta^{(4)}(x-y). }
```

二点函数与三点复合插入相耦合；继续提高插入数就得到一整套关联函数方程。正因为存在接触项，不能在时间排序乘积内部机械地套用“经典方程等于零”。

### 9.3 自由极限恢复 Feynman 传播子

令 $`g=0`$，则

```math
i(m^2-\Box_x)\Delta_0(x-y)=\delta^{(4)}(x-y).
```

因此带真空 Feynman 边界条件的解是

```math
\Delta_0(x-y)=\int\frac{-i\,d^4k}{(2\pi)^4} \frac{e^{ik(x-y)}}{k^2+m^2-i\epsilon}.
```

检验：$`(m^2-\Box)e^{ikx}=(m^2+k^2)e^{ikx}`$，在 $`\epsilon\to0^+`$ 的分布极限下得到 $`-i\delta^{(4)}(x-y)`$，再乘前面的 $`i`$ 正好给出 δ 函数。

原稿此处在四维例子中混入的 $`(2\pi)^6`$ 测度应改为 $`(2\pi)^4`$；$`(m^2-\Box)`$ 只作用一次，不应再整体平方。微分方程本身还不能唯一选出 Feynman 解，$`i\epsilon`$ 对应的边界条件是必要补充。

## 10. 主要公式与阅读索引

**表观发散度与拓扑关系：**

```math
\begin{aligned} \omega&=dN_2-2(N_1-E)=[g_E]-\sum_nV_n[g_n],\quad(N_3=1),\\ N_0-N_1+N_2-N_3&=0,\qquad 2N_1=E+\sum_nnV_n. \end{aligned}
```

**泛函导数定义与量纲：**

```math
\delta F=\sum_a\int d^dx\,\frac{\delta F}{\delta\phi_a(x)}\delta\phi_a(x), \qquad\left[\frac{\delta F}{\delta\phi_a}\right]=[F]+d-[\phi_a].
```

**作用量梯度与经典运动方程：**

```math
\frac{\delta S}{\delta\phi_a}= \frac{\partial\mathcal L}{\partial\phi_a} -\partial_\mu\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}, \qquad\frac{\delta S}{\delta\phi_a}=0\quad\text{（经典驻定条件）}.
```

**Schwinger–Dyson 方程：经典 Euler–Lagrange 表达式的量子关联函数恒等式。**

```math
\begin{aligned} &\left\langle\mathrm T\left\{ \frac{\delta S}{\delta\phi_a(x)} \phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\right\}\right\rangle\\ &=i\sum_{j=1}^n\delta_{aa_j}\delta^{(d)}(x-x_j) \left\langle\mathrm T\left\{\prod_{r\ne j}\phi_{a_r}(x_r)\right\}\right\rangle. \end{aligned}
```

右侧接触项表示局域场变分对插入的直接响应；自由二点函数中，它就是使传播子成为 Green 函数的点源。

原稿第 1—2 页为高点 1PI 顶角与盒图；第 3—6 页为拓扑计数、表观发散度和重整化；第 7—8 页为精确传播子、精确顶角与散射重建；第 9—11 页为路径积分平移、泛函导数和接触项；第 12 页为三次理论与自由传播子检验。本文第 2—4、6—7 节分别集中补充用户要求的三个主题。
