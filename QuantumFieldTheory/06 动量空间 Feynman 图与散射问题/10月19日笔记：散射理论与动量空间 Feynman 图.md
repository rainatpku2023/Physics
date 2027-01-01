# 10月19日笔记：散射理论与动量空间 Feynman 图

2026 年 10 月 19 日课堂笔记，按原稿 12 页的顺序整理。沿用此前的语雀 Markdown 格式：行内公式用单 <code>&#36;</code>，独立公式用双 <code>&#36;&#36;</code>。原稿中的计算保留并补全；第 8 节详细补出最后两圈图的动量路由、δ 函数消元和散射因子 $`T`$。图中的箭头只表示动量流向。

## 1. 理论、真空与传播子约定

采用自然单位 $`\hbar=c=1`$，度规为

```math
\eta_{\mu\nu}=\mathrm{diag}(-,+,+,+),\qquad k\cdot x=-k^0x^0+\mathbf k\cdot\mathbf x.
```

实标量场的 Lagrangian 为

```math
\mathcal L=-\frac12\partial_\mu\varphi\partial^\mu\varphi -\frac12m^2\varphi^2+\frac g{3!}\varphi^3.
```

$`|\Omega\rangle`$ 表示相互作用理论的真空。通过场平移并相应调整线性项和其他参数，选择

```math
\langle\Omega|\varphi(x)|\Omega\rangle=0.
```

这样，关联函数的连通分解中不再出现单点函数因子。原稿“可以忽略 tadpole”的含义需限定为：完整的一点子图由零真空期望值条件及其反项处理；不能仅凭这一条件删除所有含圈或所有含自能插入的图。

使用 on-shell 归一化的场：$`m`$ 是物理单粒子质量，单粒子极点的留数取为 1。树级传播子写作

```math
\Delta(x-y)=\int\frac{d^4q}{(2\pi)^4} \frac{-i\,e^{iq\cdot(x-y)}}{q^2+m^2-i\epsilon}.
```

位置空间和动量空间均用 $`\Delta`$ 表示传播子，由自变量区分；沿用原稿的 $`\widehat\Delta`$ 表示不含 $`-i`$ 的分母倒数：

```math
\widehat\Delta(q)=\frac1{q^2+m^2-i\epsilon},\qquad \Delta(q)=-i\widehat\Delta(q).
```

因此 $`\Delta(x-y)`$ 与 $`\Delta(q)`$ 是同一传播子的两种表示，满足上述 Fourier 变换关系；使用 $`\widehat\Delta(q)`$ 时需显式保留 $`-i`$ 因子。

顶点因子为 $`ig`$。原稿把 $`g\int i\,d^4y`$ 作为位置空间顶点的写法，与 $`ig\int d^4y`$ 完全相同。

## 2. 完整关联函数与连通关联函数

定义

```math
G_n(x_1,\ldots,x_n)=\langle\Omega|T\{\varphi(x_1)\cdots\varphi(x_n)\}|\Omega\rangle,
```

其连通部分记为 $`G_{n,c}`$。下标 $`c`$ 表示所有外点属于同一个连通分量。

### 2.1 五点函数：连通部分与十个二点乘三点项

由于 $`G_1=0`$，五点函数的非零分拆只有 $`5`$ 和 $`2+3`$：

```math
G_5(1,2,3,4,5)=G_{5,c}(1,2,3,4,5) +\sum_{\substack{A\subset\{1,2,3,4,5\}\\|A|=2}} G_{2,c}(A)G_{3,c}(A^c).
```

其中 $`G_{r,c}(A)`$ 表示以集合 $`A`$ 中的外点为变量的连通函数。二点子集可以选成

```math
12,13,14,15,23,24,25,34,35,45,
```

所以共有 $`\binom52=10`$ 项。若未令单点函数为零，还会有包含 $`G_1`$ 的其他分拆。

五点连通图可以是树图，也可以有圈。原稿展示了不同外点排列的链状树图，以及加入闭合回路后的图。对纯三次理论，树级五点图有三个内部顶点；固定五个外点后共有 15 个树图。

### 2.2 六点函数：三种非连通分拆

```math
\begin{aligned} G_6(1,\ldots,6)={}&G_{6,c}(1,\ldots,6)\\ &+\sum_{2+4}G_{2,c}G_{4,c} +\sum_{3+3}G_{3,c}G_{3,c} +\sum_{2+2+2}G_{2,c}G_{2,c}G_{2,c}. \end{aligned}
```

这里四点因子也必须取连通部分，否则会把 $`2+2+2`$ 重复计数。三种分拆的项数分别为

```math
N_{2+4}=\binom62=15, \qquad N_{3+3}=\frac1{2!}\binom63=10,
```

```math
N_{2+2+2}=\frac1{3!}\binom62\binom42\binom22=15.
```

分母分别消除两个三点分量、三个二点分量之间的交换重复。六点树图有原稿所画的两种无标号内部拓扑：链状和一个中心连接三个分支的形状；外点标号的排列产生不同图。

五点与六点连通图的代表拓扑 

![图 59](./images/fig059.png)

图中仅展示代表拓扑，并非列尽每个外点排列或每阶圈图。三次理论的连通图满足

```math
3V=2I+E,\qquad L=I-V+1, \qquad V=E-2+2L.
```

所以五点树图为 $`O(g^3)`$、五点一圈图为 $`O(g^5)`$；六点树图为 $`O(g^4)`$。图示的五点一圈代表图具有五个顶点、五条内线。

## 3. 四点连通函数的最低阶计算

固定 $`x_1,x_2,x_3,x_4`$，三次理论的四点树图有三种外点配对：$`12|34`$、$`13|24`$、$`14|23`$。每个图的对称因子均为 $`S_\Gamma=1`$。

四点函数的三个树图 

![图 60](./images/fig060.png)

```math
\begin{aligned} G_{4,c}(x_1,x_2,x_3,x_4) ={}&g^2\int(i\,d^4y)(i\,d^4z)\,\Delta(y-z)\\ &\times\big[ \Delta(x_1-y)\Delta(x_2-y)\Delta(x_3-z)\Delta(x_4-z)\\ &\quad+\Delta(x_1-y)\Delta(x_3-y)\Delta(x_2-z)\Delta(x_4-z)\\ &\quad+\Delta(x_1-y)\Delta(x_4-y)\Delta(x_2-z)\Delta(x_3-z) \big]+O(g^4). \end{aligned}
```

这正是原稿第 2—3 页的三个积分。所有 $`x_a`$ 都是固定外点，只有内部顶点 $`y,z`$ 需要积分。由于传播子是偶函数，可将 $`\Delta(x_3-z)`$ 写成 $`\Delta(z-x_3)`$。

补充组合因子：二阶展开带 $`1/[2!(3!)^2]`$。对于一个指定配对，交换两个顶点有 $`2!`$ 种方式，每个顶点的收缩有 $`3!`$ 种方式，总计 $`2!(3!)^2`$，恰好抵消展开分母。

## 4. On-shell 归一化与 LSZ 约化

### 4.1 单粒子态与散射过程

单粒子态采用相对论归一化：

```math
\langle\mathbf k'|\mathbf k\rangle =(2\pi)^3\,2\omega_{\mathbf k}\,\delta^{(3)}(\mathbf k-\mathbf k'), \qquad \omega_{\mathbf k}=\sqrt{\mathbf k^2+m^2}.
```

原稿的 on-shell 场归一化条件为

```math
\langle\mathbf k|\varphi(x)|\Omega\rangle=e^{-ik\cdot x}, \qquad k^0=\omega_{\mathbf k},\quad k^2=-m^2.
```

考虑两粒子散射

```math
|i\rangle=|\mathbf k_1,\mathbf k_2\rangle_{\mathrm{in}},\qquad |f\rangle=|\mathbf k'_1,\mathbf k'_2\rangle_{\mathrm{out}}.
```

先讨论真正发生动量转移、排除单纯直通或交换支撑的矩阵元。完整 $`S`$ 矩阵还包含单位算符部分；下文的 $`\mathcal A_{fi}`$ 表示连通散射部分。

### 4.2 四条外腿的 LSZ 公式

```math
\begin{aligned} \mathcal A_{fi}={}&i^4\int d^4x_1d^4x_2d^4x'_1d^4x'_2\, e^{i(k_1x_1+k_2x_2-k'_1x'_1-k'_2x'_2)}\\ &\times(m^2-\partial_{x_1}^2)(m^2-\partial_{x_2}^2) (m^2-\partial_{x'_1}^2)(m^2-\partial_{x'_2}^2)\\ &\times G_{4,c}(x_1,x_2,x'_1,x'_2). \end{aligned}
```

这里的 $`1,2`$ 是粒子或外点标签，不是时空分量；$`k_ax_a`$ 表示 Lorentz 内积。若使用极点留数为 $`Z`$ 的未归一化场，还需四条腿合计的 $`Z^{-2}`$ 因子。

### 4.3 为什么 LSZ 能截去一条外传播子

由 $`\partial_x^2e^{iq(x-y)}=-q^2e^{iq(x-y)}`$ 得

```math
\begin{aligned} (m^2-\partial_x^2)\Delta(x-y) &=\int\frac{d^4q}{(2\pi)^4} \frac{-i(m^2+q^2)}{q^2+m^2-i\epsilon}e^{iq(x-y)}\\ &=-i\delta^{(4)}(x-y). \end{aligned}
```

最后一步在 $`\epsilon\to0^+`$ 的分布意义下成立。因此

```math
i\int d^4x\,e^{\pm ikx}(m^2-\partial_x^2)\Delta(x-y) =e^{\pm iky}.
```

于是入射外腿变为 $`e^{+iky}`$，出射外腿变为 $`e^{-ik'y}`$。这是原稿“用平面波代替外点传播子”的具体步骤。

## 5. 从位置空间得到树级散射因子

### 5.1 截肢后的三个位置空间积分

将第 3 节的四点函数代入 LSZ，并令 $`x_3=x'_1,x_4=x'_2`$：

```math
\begin{aligned} \mathcal A_{fi}^{\mathrm{tree}} ={}&g^2\int(i\,d^4y)(i\,d^4z)\,\Delta(y-z)\\ &\times\big[ e^{i(k_1+k_2)y-i(k'_1+k'_2)z}\\ &\qquad+e^{i(k_1-k'_1)y+i(k_2-k'_2)z}\\ &\qquad+e^{i(k_1-k'_2)y+i(k_2-k'_1)z} \big]. \end{aligned}
```

这时内部顶点仍是位置变量，所以它是混合表述，尚未完成所有内线的动量空间变换。

### 5.2 先完整计算第一项

记 $`P=k_1+k_2`$、$`P'=k'_1+k'_2`$，利用 $`\Delta(y-z)=\Delta(z-y)`$，取

```math
\Delta(z-y)=\int\frac{-i\,d^4q}{(2\pi)^4}\, \widehat\Delta(q)e^{iq(z-y)}.
```

于是

```math
\begin{aligned} \mathcal A_s &=g^2 i^2(-i)\int\frac{d^4q}{(2\pi)^4}\widehat\Delta(q) \int d^4y\,e^{i(P-q)y}\int d^4z\,e^{i(q-P')z}\\ &=ig^2\int\frac{d^4q}{(2\pi)^4}\widehat\Delta(q) (2\pi)^4\delta^{(4)}(P-q)(2\pi)^4\delta^{(4)}(q-P')\\ &=i(2\pi)^4\delta^{(4)}(P-P')\, \frac{g^2}{P^2+m^2-i\epsilon}. \end{aligned}
```

用到的 Fourier 恒等式为

```math
\delta^{(d)}(x)=\int\frac{d^dq}{(2\pi)^d}e^{iqx}, \qquad \int d^dx\,e^{iqx}=(2\pi)^d\delta^{(d)}(q).
```

两个位置积分产生两个 δ 函数；一个用来固定内部动量，另一个保留为整体守恒条件。

### 5.3 三个道与 $`T`$ 的定义

定义散射因子

```math
\mathcal A_{fi}=i(2\pi)^4\delta^{(4)}(k_1+k_2-k'_1-k'_2)\,T_{fi}.
```

对其余两项做同样计算，得到

```math
\boxed{ T_{fi}^{\mathrm{tree}}=g^2\left[ \frac1{(k_1+k_2)^2+m^2-i\epsilon} +\frac1{(k_1-k'_1)^2+m^2-i\epsilon} +\frac1{(k_1-k'_2)^2+m^2-i\epsilon} \right]+O(g^4). }
```

树级散射的三个动量空间图 

![图 61](./images/fig061.png)

三条内部线的动量依次为 $`k_1+k_2`$、$`k_1-k'_1`$、$`k_1-k'_2`$，对应 $`s,t,u`$ 三个道。若定义

```math
s=-(k_1+k_2)^2,\qquad t=-(k_1-k'_1)^2,\qquad u=-(k_1-k'_2)^2,
```

则 $`s+t+u=4m^2`$，且

```math
T_{fi}^{\mathrm{tree}}=g^2\left[\frac1{m^2-s-i\epsilon} +\frac1{m^2-t-i\epsilon}+\frac1{m^2-u-i\epsilon}\right].
```

整体 δ 函数来自时空平移对称性，表示能量和三个方向的动量守恒。$`T`$ 不包含这个整体 δ 函数。

## 6. 动量方向、高阶修正与一般维数

### 6.1 实标量传播子不依赖所选的动量箭头方向

```math
\Delta(x)=\Delta(-x),\qquad \widehat\Delta(q)=\widehat\Delta(-q).
```

同一条内线可以选 $`q`$ 流向右，也可以选 $`-q`$ 流向左。翻转箭头时，顶点守恒式里的正负号也必须同步翻转。实标量线上的动量箭头不是粒子电荷流。

![图 62](./images/fig062.png)

左图内线向右，标为 $`q=k_1+k_2`$；右图内线向左，必须改标为 $`-q=-(k_1+k_2)`$。两图描述同一条内线，左侧顶点的守恒式分别为 $`k_1+k_2-q=0`$ 和 $`k_1+k_2+(-q)=0`$，传播子也相同。不能只反转箭头，却保留原来的动量标记。反转动量箭头时，动量标记也必须变号。

### 6.2 原稿的一圈顶点修正例子

一圈三角形顶点修正 

![图 63](./images/fig063.png)

原稿第 6 页在 $`s`$ 道的左侧三次顶点处加入三角形回路。取三条圈内线动量为 $`\ell`$、$`k_1-\ell`$、$`k_2+\ell`$，与右侧顶点相连的内线为 $`P=k_1+k_2`$。该固定外腿图有 $`V=4,I=4,L=1,S_\Gamma=1`$，所以

```math
iT_{\mathrm{triangle}}=(ig)^4\int\frac{d^4\ell}{(2\pi)^4} \Delta(\ell)\Delta(k_1-\ell)\Delta(k_2+\ell)\Delta(P).
```

等价地，

```math
T_{\mathrm{triangle}}=g^4\int\frac{-i\,d^4\ell}{(2\pi)^4} \widehat\Delta(\ell)\widehat\Delta(k_1-\ell) \widehat\Delta(k_2+\ell)\widehat\Delta(P).
```

这只是 $`O(g^4)`$ 的一个图，并非该阶完整振幅；完整结果还包括其他道、其他圈图与所需反项。圈积分需按同一正则化和重整化约定解释。

### 6.3 任意 $`d`$ 维时空

对于 $`n`$ 个入射粒子、$`n'`$ 个出射粒子的连通过程，

```math
\mathcal A_{fi}=i(2\pi)^d\delta^{(d)}\left( \sum_{a=1}^{n}k_a-\sum_{b=1}^{n'}k'_b\right)T_{fi}.
```

这里 $`d`$ 是时空维数，空间维数为 $`d-1`$；单粒子态的归一化相应改为

```math
\langle\mathbf k'|\mathbf k\rangle =(2\pi)^{d-1}2\omega_{\mathbf k}\delta^{(d-1)}(\mathbf k-\mathbf k').
```

## 7. 量纲分析

原稿用长度的幂表示量纲。为避免与质量量纲混淆，以下以 $`\ell`$ 表示长度单位。由于 $`e^{iS}`$ 中的作用量 $`S`$ 在自然单位下无量纲，

```math
[S]=1,\qquad [d^dx]=\ell^d,\qquad [\mathcal L]=\ell^{-d}.
```

由动能项与质量项，

```math
[\varphi]=\ell^{(2-d)/2},\qquad [m]=\ell^{-1},\qquad [g]=\ell^{(d-6)/2}.
```

令 $`N=n+n'`$。LSZ 中每条外腿包含 $`d^dx`$、一个二阶微分算符和一个场，故

```math
[\mathcal A_{fi}] =\ell^{dN-2N+(2-d)N/2} =\ell^{(d-2)N/2}.
```

又因为 $`[\delta^{(d)}(K)]=\ell^d`$，

```math
\boxed{[T_{fi}]=\ell^{(d-2)N/2-d}.}
```

等价的质量量纲写法为

```math
\dim_M\varphi=\frac{d-2}2,\quad \dim_M g=\frac{6-d}2, \quad \dim_M T=d-\frac{d-2}2N.
```

四维 $`2\to2`$ 过程中 $`T`$ 无量纲。树级结果 $`g^2/(q^2+m^2)`$ 的质量量纲为 $`2-2=0`$，与上式一致。

## 8. 两圈图的完整推导与最后的散射因子

本节对应原稿第 8—12 页。为把原稿的路由错误与推导逻辑分开，先重新明确每条内线的方向，再从六个顶点约束逐步消元。最终结果与原稿第 8、12 页所希望得到的七个分母一致。

### 8.1 图的结构与位置空间表达式

四个外部粒子分别接在 $`y_1,y_2,y_3,y_4`$；上边的自能泡有两个额外顶点 $`y_5,y_6`$。图的内线集合为

```math
(12),(24),(43),(35),(56)_a,(56)_b,(61).
```

两条 $`56`$ 线具有相同端点，但它们是两条独立传播子。

两圈图的位置顶点标号 

![图 64](./images/fig064.png)

该图有

```math
V=6,\qquad I=7,\qquad L=I-V+1=2.
```

固定外腿标号后，唯一非平凡的对称操作是交换泡中的两条平行内线，因此 $`S_\Gamma=2`$。

LSZ 截肢后的单图贡献为

```math
\begin{aligned} \mathcal A_\Gamma={}&\frac{g^6}{2} \int\prod_{a=1}^{6}(i\,d^4y_a)\, e^{ik_1y_1+ik_2y_2-ik'_1y_3-ik'_2y_4}\\ &\times\Delta(y_1-y_2)\Delta(y_2-y_4)\Delta(y_4-y_3) \Delta(y_3-y_5)\\ &\times[\Delta(y_5-y_6)]^2\Delta(y_6-y_1). \end{aligned}
```

它是 $`O(g^6)`$ 的一个两圈图，不代表所有两圈图之和。

### 8.2 给七条内线逐一指定动量

沿下列方向定义动量，传播子展开统一取 $`e^{ip(y_{\mathrm{end}}-y_{\mathrm{start}})}`$：

| 动量 | 方向 | 传播子的 Fourier 相位 |
| --- | --- | --- |
| $`p_1`$ | $`y_1\to y_2`$ | $`e^{ip_1(y_2-y_1)}`$ |
| $`p_2`$ | $`y_2\to y_4`$ | $`e^{ip_2(y_4-y_2)}`$ |
| $`p_3`$ | $`y_4\to y_3`$ | $`e^{ip_3(y_3-y_4)}`$ |
| $`p_4`$ | $`y_3\to y_5`$ | $`e^{ip_4(y_5-y_3)}`$ |
| $`p_5`$ | $`y_5\to y_6`$ | $`e^{ip_5(y_6-y_5)}`$ |
| $`p_6`$ | $`y_5\to y_6`$ | $`e^{ip_6(y_6-y_5)}`$ |
| $`p_7`$ | $`y_6\to y_1`$ | $`e^{ip_7(y_1-y_6)}`$ |

利用 $`\Delta`$ 为偶函数，这些方向完全等价于位置空间乘积。六个顶点的指数系数依次是

```math
\begin{aligned} Q_1&=k_1-p_1+p_7, & Q_2&=k_2+p_1-p_2,\\ Q_3&=-k'_1+p_3-p_4, & Q_4&=-k'_2+p_2-p_3,\\ Q_5&=p_4-p_5-p_6, & Q_6&=p_5+p_6-p_7. \end{aligned}
```

逐项相加，所有内线动量消失，留下

```math
\sum_{a=1}^{6}Q_a=K,\qquad K\equiv k_1+k_2-k'_1-k'_2.
```

这已经说明：六个顶点约束中只有五个能够独立固定内部动量，第六个约束要求总外部动量守恒。

### 8.3 积掉全部位置变量，并核算 $`2\pi`$ 与 $`i`$

在每个传播子中代入

```math
\Delta(y_b-y_a)=\int\frac{-i\,d^4p}{(2\pi)^4} \widehat\Delta(p)e^{ip(y_b-y_a)},
```

再用 $`\int d^4y_a\,e^{iQ_ay_a}=(2\pi)^4\delta^{(4)}(Q_a)`$，得到

```math
\mathcal A_\Gamma= \frac{g^6}{2}\,i^6(-i)^7(2\pi)^{-4} \int\prod_{j=1}^{7}d^4p_j\, \prod_{j=1}^{7}\widehat\Delta(p_j) \prod_{a=1}^{6}\delta^{(4)}(Q_a).
```

其中七个传播子给出 $`(2\pi)^{-28}`$，六个位置积分给出 $`(2\pi)^{24}`$，所以净因子为 $`(2\pi)^{-4}`$；同时

```math
i^6(-i)^7=-i.
```

注意，此时还没有抽出整体 $`i(2\pi)^4\delta^{(4)}(K)`$，所以这个式子仍是 $`\mathcal A_\Gamma`$，不能直接叫作 $`T_\Gamma`$。

### 8.4 五次消元与必须保留的第六个 δ 函数

选 $`p_5,p_7`$ 为独立变量，依次做以下五次积分：

| 积分变量 | 使用的约束 | 代换结果 |
| --- | --- | --- |
| $`p_1`$ | $`Q_1=0`$ | $`p_1=k_1+p_7`$ |
| $`p_2`$ | $`Q_2=0`$ | $`p_2=k_2+p_1=k_1+k_2+p_7`$ |
| $`p_3`$ | $`Q_4=0`$ | $`p_3=p_2-k'_2=k_1+k_2-k'_2+p_7`$ |
| $`p_4`$ | $`Q_3=0`$ | $`p_4=p_3-k'_1=K+p_7`$ |
| $`p_6`$ | $`Q_5=0`$ | $`p_6=p_4-p_5=K+p_7-p_5`$ |

这些都是系数为 $`\pm1`$ 的线性代换，Jacobian 的绝对值为 1。剩下的约束变成

```math
Q_6=p_5+p_6-p_7=K,
```

因此留下的正是 $`\delta^{(4)}(K)`$。

原稿第 10 页“Now all the Deltas are gone”应改成：五个 δ 函数用于内部动量积分，最后一个成为总能量动量守恒 δ 函数。若把它也删去，就无法正确区分完整散射矩阵元与 $`T`$。

### 8.5 改用与原稿最终图一致的两个圈动量

令

```math
\ell_2=k_1+p_7,\qquad \ell_1=-p_5.
```

这个线性变换的 Jacobian 绝对值也是 1。在整体 $`\delta^{(4)}(K)`$ 的支撑上，可在其余因子中使用 $`K=0`$，从而

```math
\begin{aligned} p_1&=\ell_2,\\ p_2&=\ell_2+k_2,\\ p_3&=\ell_2+k_2-k'_2,\\ p_4&=\ell_2-k_1,\\ p_5&=-\ell_1,\\ p_6&=\ell_1+\ell_2-k_1,\\ p_7&=\ell_2-k_1. \end{aligned}
```

由于 $`\widehat\Delta(-\ell_1)=\widehat\Delta(\ell_1)`$，七个传播子的乘积成为

```math
\begin{aligned} \mathcal P(\ell_1,\ell_2)={}& \widehat\Delta(\ell_2) \widehat\Delta(\ell_2+k_2) \widehat\Delta(\ell_2+k_2-k'_2)\\ &\times[\widehat\Delta(\ell_2-k_1)]^2 \widehat\Delta(\ell_1) \widehat\Delta(\ell_1+\ell_2-k_1). \end{aligned}
```

两圈图的完整动量路由 

![图 65](./images/fig065.png)

平方因子并不是把泡中的两条线当成同一动量：它来自泡两侧的两段串联线 $`35`$ 与 $`61`$，它们都承载 $`\ell_2-k_1`$。泡内部两条线则分别承载 $`-\ell_1`$ 和 $`\ell_1+\ell_2-k_1`$。

### 8.6 抽出守恒因子，得到最终 $`T_\Gamma`$

消元后的完整单图贡献为

```math
\mathcal A_\Gamma=-\frac{ig^6}{2(2\pi)^4}\, \delta^{(4)}(K)\int d^4\ell_1d^4\ell_2\,\mathcal P(\ell_1,\ell_2).
```

现在和定义

```math
\mathcal A_\Gamma=i(2\pi)^4\delta^{(4)}(K)\,T_\Gamma
```

比较系数，得到

```math
\boxed{ T_\Gamma=\frac{g^6}{2} \int\frac{-i\,d^4\ell_1}{(2\pi)^4} \int\frac{-i\,d^4\ell_2}{(2\pi)^4}\, \mathcal P(\ell_1,\ell_2). }
```

完全展开分母即为

```math
\boxed{ \begin{aligned} T_\Gamma=-\frac{g^6}{2} \int\frac{d^4\ell_1}{(2\pi)^4}\frac{d^4\ell_2}{(2\pi)^4} \frac1{ (\ell_1^2+m^2-i\epsilon) [(\ell_1+\ell_2-k_1)^2+m^2-i\epsilon]}\\ \times\frac1{ (\ell_2^2+m^2-i\epsilon) [(\ell_2+k_2)^2+m^2-i\epsilon] [(\ell_2+k_2-k'_2)^2+m^2-i\epsilon]}\\ \times\frac1{[(\ell_2-k_1)^2+m^2-i\epsilon]^2}. \end{aligned} }
```

这与原稿第 8 页预期的形式一致。两个圈测度中的 $`(-i)^2=-1`$ 已明确写成整体负号。

两点检查：七个内传播子对应七个分母（含一个平方）；四维下 $`g^6`$ 的质量量纲为 6、两次积分为 8、七个传播子为 $`-14`$，总量纲 $`6+8-14=0`$，符合四点 $`T`$ 无量纲。

这里完成的是该图的形式积分表达式。该图含需重整化的自能子图，不能把它当成已经求出数值的有限完整振幅；若继续计算，还需指定正则化及反项。

## 9. 从本例归纳动量空间 Feynman 规则

对于实 $`\varphi^3`$ 理论的一个连通、截肢散射图：

1. 固定外部入射与出射动量，并给每条内部线选择方向。

2. 在每个顶点施加动量守恒；每个三次顶点贡献 $`ig`$。

3. 每条内部线贡献 $`\Delta(q)=-i/(q^2+m^2-i\epsilon)`$。

4. 每个独立圈动量积分 $`\int d^d\ell/(2\pi)^d`$。

5. 除以固定外腿标号下的图对称因子 $`S_\Gamma`$。

6. 外部粒子取 on-shell，外腿传播子已被 LSZ 截去。抽出整体 $`i(2\pi)^d\delta^{(d)}(\sum k_{\mathrm{in}}-\sum k_{\mathrm{out}})`$ 后，剩下的是 $`T_\Gamma`$。

若已使用顶点守恒并单独抽出整体 δ 函数，直接计算的是

```math
iT_\Gamma=\frac1{S_\Gamma}(ig)^V \int\prod_{r=1}^{L}\frac{d^d\ell_r}{(2\pi)^d} \prod_{e=1}^{I}\left[-i\widehat\Delta(q_e)\right].
```

用 $`I=V+L-1`$ 化简 $`i`$ 因子，也可写为

```math
\boxed{ T_\Gamma=\frac{g^V}{S_\Gamma} \int\prod_{r=1}^{L}\frac{-i\,d^d\ell_r}{(2\pi)^d} \prod_{e=1}^{I}\widehat\Delta(q_e). }
```

后一式适用于这里采用的三次耦合及符号约定。使用时不能再额外给每条线乘一个 $`-i`$，否则会重复计算。

## 10. 三种表述的关系与原稿校正

原稿最后一页强调的三个阶段可以明确区分为：

| 阶段 | 外腿处理 | 内部变量 | 对应对象 |
| --- | --- | --- | --- |
| 位置空间关联函数 | 有外点与外传播子 | $`x_a,y_v`$ | $`G_{4,c}`$ |
| LSZ 后的混合表述 | 外传播子替换为平面波 | 内线仍为 $`\Delta(y_v-y_w)`$ | $`\mathcal A_{fi}`$ 的位置积分 |
| 完整动量空间表述 | 外部 on-shell 动量 | 独立圈动量与动量传播子 | 抽出守恒因子后的 $`T`$ |

同一个图的拓扑没有改变，改变的是外腿处理和内部传播子的表示方法。

本次整理校正或补全的关键位置如下：

- 第 1 页：六点分解的 $`2+4`$ 项必须使用连通四点函数；计数分别为 15、10、15。

- 第 3—5 页：统一使用 $`(-,+,+,+)`$ 度规与 $`-i/(q^2+m^2-i\epsilon)`$，保留顶点与传播子中的全部 $`i`$ 因子。

- 第 7 页：作用量在自然单位下无量纲；$`\mathcal L`$ 才具有长度的 $`-d`$ 次方量纲。

- 第 8—11 页：重新按有向内线列出六个顶点方程，消除原稿边标号和指数下标不一致的问题。原稿第 8 页第一处顶点积分末端应到 $`y_6`$，不是 $`y_2`$。

- 第 10—11 页：不能把六个 δ 函数全部消去；最后一个必须保留为整体守恒因子，且只有在该 δ 函数的支撑上才能使用总动量守恒化简其余分母。

- 最后的结果是一个指定两圈图的 $`T_\Gamma`$，并不是该阶所有图之和；对称因子 $`1/2`$、两次圈积分、七个传播子以及平方因子的来源均已补齐。

## 11. 原稿页码索引

| 原稿页码 | 本文对应内容 |
| --- | --- |
| 1 | 真空条件，五点与六点函数的连通分解 |
| 2 | 六点树图拓扑，四点树图的三个位置积分 |
| 3 | 四点函数整理，on-shell 条件，LSZ |
| 4 | 外腿截肢恒等式与散射位置积分 |
| 5 | Fourier 积分、守恒 δ 函数、树级 $`T`$ |
| 6 | 动量箭头、一圈例子、一般时空维数 |
| 7 | 长度量纲与散射因子量纲 |
| 8 | 两圈图结构、位置空间表达式、预期结果 |
| 9 | 内线 Fourier 展开与六个顶点约束 |
| 10 | 内部动量积分消元与整体守恒因子 |
| 11 | 圈动量重命名、七个分母与最终 $`T_\Gamma`$ |
| 12 | 位置空间、混合表述与完整动量空间的关系 |
