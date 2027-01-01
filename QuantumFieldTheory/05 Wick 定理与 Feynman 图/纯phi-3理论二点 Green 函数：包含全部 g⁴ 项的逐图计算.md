# 纯phi-3理论二点 Green 函数：包含全部 g⁴ 项的逐图计算

接续 2026 年 10 月 12 日与 14 日笔记。本文计算归一化的完整二点函数，逐图列出全部贡献；另给出连通二点函数。相互作用真空记为 $`|\Omega\rangle`$，自由真空记为 $`|0\rangle_0`$。保留 tadpole，不作正规序，不预设一点函数为零。

“计算到 $`O(g^4)`$”在这里指保留 $`g^0,g^2,g^4`$，余项写作 $`O(g^6)`$。所有图均含固定的外点标签 $`x,y`$。最终有自由图 1 幅、二阶图 3 幅、四阶图 16 幅，共 20 幅。

## 1. 理论、传播子与计算对象

沿用 $`\eta_{\mu\nu}=\operatorname{diag}(-,+,+,+)`$，取

```math
\mathcal L=-\frac12(\partial\varphi)^2-\frac12m^2\varphi^2+\frac g{3!}\varphi^3, \qquad \gamma=0.
```

欲计算的实时间对象是

```math
G_M^{(2)}(x,y)=\langle\Omega|T\hat\varphi_H(x)\hat\varphi_H(y)|\Omega\rangle.
```

为使对称因子和积分的结构清楚，先计算它的 Euclidean 延拓：

```math
G_E^{(2)}(x,y)=\frac{\langle\phi(x)\phi(y)e^{V_I}\rangle_0}{\langle e^{V_I}\rangle_0}, \qquad V_I=\frac g6\int d^4z_E\,\phi(z)^3,
```

```math
\Delta(x-y):=\langle\phi(x)\phi(y)\rangle_0 =\int\frac{d^4k_E}{(2\pi)^4}\frac{e^{ik_E\cdot(x-y)}}{k_E^2+m^2}.
```

这里的 $`\langle\cdots\rangle_0`$ 是自由 Gaussian 平均，Wick 定理只用于这个平均。最终 $`G_E^{(2)}`$ 是相互作用理论的关联函数，不是自由真空中的二点平均。

四维的 $`\Delta(0)`$ 和圈积分含紫外发散；本文给出完整的未重整化微扰积分表达式，所有项理解为在同一正则化下。没有选定重整化条件时，不能把它们替换为唯一的有限数值。纯实三次势的真空仍按前文所述的背景附近形式微扰理解。

## 2. 从第一份笔记的真空泡抵消开始

记未归一化分子与真空因子为

```math
\mathcal N(x,y)=\Delta(x-y)+g^2N_2(x,y)+g^4N_4(x,y)+O(g^6),
```

```math
Z=1+g^2Z_2+g^4Z_4+O(g^6).
```

$`N_2,N_4,Z_2,Z_4`$ 的定义不含已提取的 $`g`$ 幂。指数展开给出

```math
N_2=\frac1{2!6^2}\int d^4u_E\,d^4v_E\, \langle\phi(x)\phi(y)\phi(u)^3\phi(v)^3\rangle_0,
```

```math
N_4=\frac1{4!6^4}\int\prod_{i=1}^4d^4z_{i,E}\, \left\langle\phi(x)\phi(y)\prod_{i=1}^4\phi(z_i)^3\right\rangle_0.
```

于是

```math
\boxed{ G_E^{(2)}=\Delta+g^2(N_2-Z_2\Delta) +g^4\big[N_4-Z_2N_2+(Z_2^2-Z_4)\Delta\big]+O(g^6). }
```

这个比值展开恰好删除独立真空泡。因此后面直接列举“每个连通分支至少含一个外点”的图，等价于完成上述相减，而不是另外假设整幅图连通。

纯三次理论的二点图满足 $`2+3V=2N_1`$，所以 $`V`$ 必须为偶数。到本阶只需 $`V=0,2,4`$。

## 3. 每幅图的完整权重与简记

图中大黑点是固定外点，小黑点是三次内部顶点；内部数字 $`i`$ 表示坐标 $`z_i`$。定义

```math
a_i:=\Delta(x-z_i),\qquad b_i:=\Delta(y-z_i),\qquad d_{ij}:=\Delta(z_i-z_j),\qquad\delta:=\Delta(0),
```

```math
\int_{12}:=\int d^4z_{1,E}\,d^4z_{2,E}, \qquad \int_{1234}:=\int\prod_{i=1}^4d^4z_{i,E}.
```

每个积分均作用于其后完整传播子乘积。**内部数字对应的点全部积分；外点 **$`x,y`$** 不积分。**

若某图有 $`V`$ 个内部三次顶点，则

```math
\boxed{\mathcal A_{\Gamma,E}(x,y)=\frac{g^V}{S_\Gamma} \int\prod_{i=1}^Vd^4z_{i,E}\prod_{\text{图中所有线 }(ab)}\Delta(z_a-z_b).}
```

该式包括外点到内部顶点的传播线；自环对应 $`\delta`$。$`S`$ 已包含指数展开阶乘与 Wick 收缩的合并，不应再除以 $`V!`$ 或 $`6^V`$。

沿用第二份笔记的连接矩阵公式：

```math
S=F(C)\prod_{i<j}C_{ij}!\prod_iC_{ii}!!, \qquad C_{ii}=2\times\text{自环数}.
```

$`F(C)`$ 只数保持矩阵不变的同类内部顶点置换，外点标签逐个固定。

## 4. 自由图及全部 g² 图

自由图 

![图 49](./images/fig049.png)

```math
\mathcal A_0(x,y)=\frac11\Delta(x-y).
```

二阶的三幅图 

![图 50](./images/fig050.png)

二阶三幅图分别为双线圈图、连通 tadpole 图、两个外点各自连接 tadpole 的非连通图：

```math
\mathcal B_1=\frac{g^2}{2}\int_{12}a_1b_2d_{12}^2,
```

```math
\mathcal B_2=\frac{g^2}{2}\int_{12}a_1b_1d_{12}\delta,
```

```math
\mathcal B_3=\frac{g^2}{4}\int_{12}a_1b_2\delta^2.
```

$`\mathcal B_1`$ 的 $`S=2`$ 来自平行线互换；$`\mathcal B_2`$ 的 $`S=2`$ 来自自环翻转；$`\mathcal B_3`$ 的 $`S=4`$ 来自两个自环翻转。最后一图没有额外的分支互换 $`2!`$，因为两个分支分别属于固定的 $`x`$ 和 $`y`$。

因此

```math
G_E^{(2)}=\Delta(x-y)+\mathcal B_1+\mathcal B_2+\mathcal B_3+O(g^4).
```

这正是 10 月 12 日笔记二点函数取 $`\gamma=0`$ 的结果。

## 5. 全部 g⁴ 连通图：C1—C10

四阶连通图 C1—C5 

![图 51](./images/fig051.png)

![图 52](./images/fig052.png)

四阶连通图 C6—C10

逐图对应的完整积分如下。每一行都含四个内部顶点积分；图号与图中标签一致。

```math
\mathcal C_{1}=\frac{g^4}{2}\int_{1234}a_1 b_4 d_{12} d_{13} d_{23} d_{24} d_{34}.
```

```math
\mathcal C_{2}=\frac{g^4}{2}\int_{1234}a_1 b_4 d_{14} d_{12} d_{23}^{2} d_{34}.
```

```math
\mathcal C_{3}=\frac{g^4}{4}\int_{1234}a_1 b_1 d_{12} d_{23} d_{24} d_{34}^{2}.
```

```math
\mathcal C_{4}=\frac{g^4}{4}\int_{1234}a_1 b_4 d_{12}^{2} d_{23} d_{34}^{2}.
```

```math
\mathcal C_{5}=\frac{g^4}{2}\int_{1234}a_1 b_4 \delta d_{14} d_{12} d_{24} d_{23}.
```

```math
\mathcal C_{6}=\frac{g^4}{4}\int_{1234}a_1 b_1 \delta d_{12} d_{23}^{2} d_{34}.
```

```math
\mathcal C_{7}=\frac{g^4}{4}\int_{1234}a_1 b_4 \delta d_{12}^{2} d_{24} d_{34}.
```

```math
\mathcal C_{8}=\frac{g^4}{4}\int_{1234}a_1 b_4 \delta d_{12} d_{24}^{2} d_{13}.
```

```math
\mathcal C_{9}=\frac{g^4}{4}\int_{1234}a_1 b_4 \delta^{2} d_{14} d_{12} d_{34}.
```

```math
\mathcal C_{10}=\frac{g^4}{8}\int_{1234}a_1 b_1 \delta^{2} d_{12} d_{23} d_{24}.
```

对称因子的来源如下：

| 图 | $`F(C)`$ | 平行线阶乘 | 自环双阶乘 | $`S`$ |
| --- | --- | --- | --- | --- |
| C1 | 2（交换 2、3） | 1 | 1 | 2 |
| C2 | 1 | 2 | 1 | 2 |
| C3 | 2（交换 3、4） | 2 | 1 | 4 |
| C4 | 1 | 4 | 1 | 4 |
| C5 | 1 | 1 | 2 | 2 |
| C6 | 1 | 2 | 2 | 4 |
| C7 | 1 | 2 | 2 | 4 |
| C8 | 1 | 2 | 2 | 4 |
| C9 | 1 | 1 | 4 | 4 |
| C10 | 2（交换 3、4） | 1 | 4 | 8 |

C7、C8 是双线圈与 tadpole 在外点两侧的两种分配。它们在固定外点标签下是不同图，必须分别计入；不能把交换外点作为单幅图的对称性。某些条件下积分值相同，仍应先按带标签图正确计数，再合并相等积分。

每幅四阶连通图均有 $`N_0=6`$、$`N_1=7`$、$`N_3=1`$，所以独立圈数 $`N_2=7-6+1=2`$。这里数的是包括自环和 tadpole 子图的独立圈，不是仅沿外点之间主路径看到的圈。

## 6. 全部 g⁴ 非连通图：D1—D6

四阶非连通图 

![图 53](./images/fig053.png)

这六幅图每个分支都含外点，因此都属于完整的归一化二点函数。它们不是要由真空分母删去的真空泡。

```math
\mathcal D_{1}=\frac{g^4}{8}\int_{1234}a_1 b_4 \delta d_{12} d_{13} d_{23}^{2}.
```

```math
\mathcal D_{2}=\frac{g^4}{8}\int_{1234}a_1 b_2 \delta d_{23} d_{24} d_{34}^{2}.
```

```math
\mathcal D_{3}=\frac{g^4}{8}\int_{1234}a_1 b_4 \delta^{2} d_{12}^{2} d_{23}.
```

```math
\mathcal D_{4}=\frac{g^4}{8}\int_{1234}a_1 b_2 \delta^{2} d_{23}^{2} d_{34}.
```

```math
\mathcal D_{5}=\frac{g^4}{16}\int_{1234}a_1 b_4 \delta^{3} d_{12} d_{13}.
```

```math
\mathcal D_{6}=\frac{g^4}{16}\int_{1234}a_1 b_2 \delta^{3} d_{23} d_{24}.
```

D1、D2 为“一点三阶双线三角形 × 一点一阶 tadpole”的两种外点分配；D3、D4 为“一点三阶双线链 × 一点一阶 tadpole”的两种分配；D5、D6 为“一点三阶双 tadpole 分叉 × 一点一阶 tadpole”的两种分配。

D1—D4 的 $`S=8`$，D5—D6 的 $`S=16`$。两种外点分配已分别列图，不能再漏掉另一幅，也不能额外给每幅除以交换外点的 $`2`$。

四阶非连通图的总独立圈数为 $`N_2=7-6+2=3`$。完整二点函数的非连通部分是两个一点函数的乘积，多出的圈数与连通分支数的增加一致。

## 7. 最后的完整表达式

为了把全部结果集中在一个公式中，定义下列传播子多项式：

```math
P_2=\frac{a_1b_2d_{12}^2}{2}+\frac{a_1b_1d_{12}\delta}{2} +\frac{a_1b_2\delta^2}{4}.
```

四阶连通部分为

```math
\begin{aligned} P_{4,c}={}& \frac{a_1b_4d_{12}d_{13}d_{23}d_{24}d_{34}}2 +\frac{a_1b_4d_{14}d_{12}d_{23}^2d_{34}}2\\ &+\frac{a_1b_1d_{12}d_{23}d_{24}d_{34}^2}4 +\frac{a_1b_4d_{12}^2d_{23}d_{34}^2}4\\ &+\frac{\delta a_1b_4d_{14}d_{12}d_{24}d_{23}}2 +\frac{\delta a_1b_1d_{12}d_{23}^2d_{34}}4\\ &+\frac{\delta a_1b_4d_{12}^2d_{24}d_{34}}4 +\frac{\delta a_1b_4d_{12}d_{24}^2d_{13}}4\\ &+\frac{\delta^2a_1b_4d_{14}d_{12}d_{34}}4 +\frac{\delta^2a_1b_1d_{12}d_{23}d_{24}}8. \end{aligned}
```

四阶非连通部分为

```math
\begin{aligned} P_{4,d}={}& \frac{\delta a_1b_4d_{12}d_{13}d_{23}^2}{8} +\frac{\delta a_1b_2d_{23}d_{24}d_{34}^2}{8}\\ &+\frac{\delta^2a_1b_4d_{12}^2d_{23}}8 +\frac{\delta^2a_1b_2d_{23}^2d_{34}}8\\ &+\frac{\delta^3a_1b_4d_{12}d_{13}}{16} +\frac{\delta^3a_1b_2d_{23}d_{24}}{16}. \end{aligned}
```

所求完整二点 Green 函数是

```math
\boxed{ G_E^{(2)}(x,y)=\Delta(x-y) +g^2\int d^4z_{1,E}\,d^4z_{2,E}\,P_2 +g^4\int\prod_{i=1}^4d^4z_{i,E}\,[P_{4,c}+P_{4,d}] +O(g^6). }
```

这是一份包含全部图及其权重的最终积分表达式。即使 $`P`$ 写作乘积和多项式，外面的内部积分不可省略。

## 8. 用一点函数串起两次笔记，并提取连通二点函数

10 月 12 日笔记中的无真空泡一点函数，在纯三次理论下可写成

```math
\langle\phi(x)\rangle=g f_1(x)+g^3f_3(x)+O(g^5),
```

```math
f_1(x)=\frac\delta2\int d^4u_E\,\Delta(x-u),
```

```math
\begin{aligned} f_3(x)=\int d^4u_E\,d^4v_E\,d^4w_E\,\Delta(x-u) \left[\frac{\Delta(u-v)\Delta(u-w)\Delta(v-w)^2}{4} +\frac{\delta\Delta(u-v)^2\Delta(v-w)}4 +\frac{\delta^2\Delta(u-v)\Delta(u-w)}8\right]. \end{aligned}
```

分别是三阶双线三角形、双线链和双 tadpole 分叉。

一点函数相乘给出

```math
\langle\phi(x)\rangle\langle\phi(y)\rangle =g^2 f_1(x)f_1(y) +g^4[f_3(x)f_1(y)+f_1(x)f_3(y)]+O(g^6).
```

逐图有

```math
\boxed{\mathcal B_3=g^2f_1(x)f_1(y),\qquad \sum_{j=1}^6\mathcal D_j=g^4[f_3(x)f_1(y)+f_1(x)f_3(y)].}
```

因此连通二点函数为

```math
\boxed{ G_{E,c}^{(2)}(x,y)=\Delta(x-y) +g^2\int_{12}\left[\frac{a_1b_2d_{12}^2}{2} +\frac{\delta a_1b_1d_{12}}2\right] +g^4\int_{1234}P_{4,c}+O(g^6). }
```

逻辑由此完整闭合：自由 Wick 收缩产生分子图；连接矩阵给出各拓扑的 $`1/S`$；分母删除独立真空泡；再减去一点函数乘积，才得到连通二点函数。

10 月 14 日笔记讨论的场平移 $`\hat\Phi_H=\hat\varphi_H-v`$，若选择 $`v=\langle\Omega|\hat\varphi_H|\Omega\rangle`$，则 $`\langle\hat\Phi_H\rangle=0`$，且在同一个物理真空中

```math
\langle\Omega|T\hat\Phi_H(x)\hat\Phi_H(y)|\Omega\rangle =G_M^{(2)}(x,y)-v^2=G_{M,c}^{(2)}(x,y).
```

但若改用平移后的质量作自由传播子，就会重新组织微扰级数，不能直接删掉旧展开中的 tadpole 图而保持所有其他项不动。

## 9. 转回 Minkowski Green 函数

对每幅图统一替换：内部顶点 $`g\mapsto ig`$，内部积分 $`d^4z_E\mapsto d^4z`$，每条线 $`\Delta\mapsto\Delta_{F,0}`$，其中

```math
\Delta_{F,0}(x-y)={}_0\langle0|T\hat\varphi_I(x)\hat\varphi_I(y)|0\rangle_0 =\int\frac{-i\,d^4k}{(2\pi)^4}\frac{e^{ik\cdot(x-y)}}{k^2+m^2-i\epsilon}.
```

令 $`P_2^F,P_{4,c}^F,P_{4,d}^F`$ 为前述多项式以 $`\Delta_{F,0}`$ 构造的版本，则

```math
\boxed{ G_M^{(2)}(x,y)=\Delta_{F,0}(x-y) +(ig)^2\int d^4z_1\,d^4z_2\,P_2^F +(ig)^4\int\prod_{i=1}^4d^4z_i\,[P_{4,c}^F+P_{4,d}^F]+O(g^6). }
```

这不是散射振幅 $`\mathcal T`$，因此外传播线须保留；不能直接用老师散射规则中“外线为 1”的截肢表达式取代它。

## 10. 如何确认没有漏图或重复计数？

附带的枚举代码先生成度数为 $`(1,1,3,\ldots,3)`$ 的所有无向连接矩阵（允许自环和平行线），再只对内部点作置换归类，并删除不含外点的分支。结果为：

| 内部三次顶点数 | 未除真空因子的全部拓扑 | 归一化后连通图 | 归一化后非连通图 | 归一化后合计 |
| --- | --- | --- | --- | --- |
| 0 | 1 | 1 | 0 | 1 |
| 2 | 5 | 2 | 1 | 3 |
| 4 | 30 | 10 | 6 | 16 |

未归一化二阶的另外两图是自由外线乘二阶真空图。未归一化四阶的其余 14 图都含独立真空分支，不计入最终归一化结果。

还进行了两个独立组合核对：

1. 将每个带编号矩阵的 Wick 收缩数相加，二阶得到 $`7!!=105`$，四阶得到 $`13!!=135135`$，与完全配对数吻合。

2. 将全部传播子形式上设为 $`1`$、积分形式上视为 $`1`$，最终二阶权重和为 $`5/4`$，四阶为 $`15/4`$。这与零维自由 Gaussian 比值的展开一致：

```math
\frac{\langle q^2e^{gq^3/6}\rangle_{0,\mathrm{0D}}}{\langle e^{gq^3/6}\rangle_{0,\mathrm{0D}}} =1+\frac54g^2+\frac{15}4g^4+O(g^6),\qquad \langle q^2\rangle_{0,\mathrm{0D}}=1.
```

第二项核对只检查组合系数，不是把真实四维传播子或积分近似为 $`1`$。逐图的矩阵、度数、对称因子和无重复性另已核对。

## 11. 资料包内容

- 本 Markdown：完整推导、20 幅图与最终表达式。

- figures：每幅图的单独 PNG 与按阶汇总的图组。

- enumerate_diagrams.py：独立枚举带固定外点标签的全部拓扑并核对 Wick 总数。

- build_note.py、write_note.py：编号、对称因子核对、绘图与文稿生成。

- numbered_diagrams.json：正文每幅相互作用图的连接矩阵；点序为 $`x,y,1,2,\ldots`$。

保持 Markdown 与 figures 在同目录即可查看图文；导入语雀时上传对应图组。
