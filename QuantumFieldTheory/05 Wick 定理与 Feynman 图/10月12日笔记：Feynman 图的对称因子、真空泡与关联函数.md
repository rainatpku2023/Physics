# 10月12日笔记：Feynman 图的对称因子、真空泡与关联函数

以本次手写笔记的 11 页为主整理，保留开头承接 9 月 30 日的回顾、各阶图形分类、组合计数和真空泡消去的推导。对原稿中漏写的耦合常数幂次、积分及容易混淆的连通性作了校正；新增解释用于补足原推理。

行内公式采用单美元符号，独立公式采用双美元符号。全部 Feynman 图均由随附 LaTeX/TikZ 源文件重新绘制。图片中的细黑点表示三次内部顶点，叉号表示线性源顶点，大黑点表示固定外点。

## 1. 相互作用理论与路径积分的回顾

沿用之前的度规 $`\eta_{\mu\nu}=\operatorname{diag}(-,+,+,+)`$，所以 $`k^2=-(k^0)^2+\mathbf k^2`$。Minkowski 场算符记为 $`\hat\varphi`$，路径积分中的普通数值场不加帽子；Wick 转动后的场记为 $`\phi`$。

考虑带线性项的实标量 $`\varphi^3`$ 理论：

```math
\mathcal L =-\frac12\partial_\mu\varphi\,\partial^\mu\varphi -\frac12m^2\varphi^2 +\frac{g}{3!}\varphi^3+\gamma\varphi.
```

Euclidean 自由作用量与相互作用插入为

```math
S_E^0=\int d^4x_E\left[\frac12(\partial_a\phi)^2+\frac12m^2\phi^2\right], \qquad V_I[\phi]=\int d^4x_E\left[\frac{g}{3!}\phi^3+\gamma\phi\right].
```

完整 Euclidean 作用量是 $`S_E=S_E^0-V_I`$，所以积分权重为 $`e^{-S_E^0+V_I}`$。笔记中相互作用指数前的正号来自此约定。

定义自由理论的 Gaussian 平均：

```math
\langle B\rangle_0 =\frac{\int\mathcal D\phi\,B[\phi]e^{-S_E^0}} {\int\mathcal D\phi\,e^{-S_E^0}}.
```

相互作用理论的 Euclidean $`N`$ 点函数为

```math
G_E^{(N)}(x_1,\ldots,x_N) =\frac{\langle\phi(x_1)\cdots\phi(x_N)e^{V_I}\rangle_0} {\langle e^{V_I}\rangle_0}.
```

解析延拓回实时间后，它对应

```math
\langle0|T\{\hat\varphi(x_1)\cdots\hat\varphi(x_N)\}|0\rangle.
```

为突出分子和分母的区别，下面记

```math
\mathcal N^{(N)}(x_1,\ldots,x_N) :=\langle\phi(x_1)\cdots\phi(x_N)e^{V_I}\rangle_0, \qquad G:=\langle e^{V_I}\rangle_0.
```

$`G`$ 是原笔记中的真空图因子，$`\mathcal N^{(N)}`$ 是尚未除以 $`G`$ 的分子。

### 1.1 自由传播子与 Wick 转动

Euclidean 传播子记为

```math
\Delta(x-y):=\langle\phi(x)\phi(y)\rangle_0 =\int\frac{d^4k_E}{(2\pi)^4} \frac{e^{ik_E\cdot(x_E-y_E)}}{k_E^2+m^2}.
```

使用 $`x_4=ix^0`$、$`k_4=ik^0`$ 解析延拓后，本文度规下的 Feynman 传播子是

```math
\Delta_F(x-y) =\int\frac{-i\,d^4k}{(2\pi)^4} \frac{e^{ik\cdot(x-y)}}{k^2+m^2-i\epsilon}.
```

笔记还回顾了测度转换。沿可作 Wick 变形的时间围道，$`t=-i\tau`$、$`dt=-i\,d\tau`$，故

```math
\int d^4x_E\,F_E(x_E) =i\int_C d^4x\,F(x).
```

这里 $`F_E`$ 和 $`F`$ 是相应的解析延拓，$`C`$ 含真空边界条件；不能把这个关系理解为任意实函数的积分恒等式。后续组合计数都在 Euclidean 表述中进行。

### 1.2 开头回顾的两个简单图

一个三次顶点与一个源顶点给出

```math
G_{1,1} =\frac{g\gamma}{3!}\int d^4x_E\,d^4y_E\, \langle\phi(x)^3\phi(y)\rangle_0 =\frac{g\gamma}{2}\int d^4x_E\,d^4y_E\, \Delta(0)\Delta(x-y).
```

其中有 $`3`$ 种办法选择与 $`y`$ 配对的 $`x`$ 场，余下两条腿形成 tadpole。其对称因子为 $`S=2`$。

两个相同源顶点给出

```math
G_{0,2} =\frac{\gamma^2}{2!}\int d^4x_E\,d^4y_E\,\Delta(x-y), \qquad S=2.
```

低阶真空图回顾 

![图 36](./images/fig036.png)

## 2. 微扰展开与对称因子

### 2.1 用顶点数标记阶数

展开相互作用指数：

```math
\begin{aligned} G &=\sum_{n_g,n_\gamma=0}^{\infty}G_{n_g,n_\gamma},\\ G_{n_g,n_\gamma} &=\frac{(g/3!)^{n_g}\gamma^{n_\gamma}}{n_g!n_\gamma!} \left\langle \left(\int d^4x_E\,\phi(x)^3\right)^{n_g} \left(\int d^4y_E\,\phi(y)\right)^{n_\gamma} \right\rangle_0. \end{aligned}
```

每个内部顶点有自己的独立积分变量。例如

```math
\left(\int d^4x_E\,\phi(x)^3\right)^2 =\int d^4x_E\,d^4y_E\,\phi(x)^3\phi(y)^3.
```

因为自由 Gaussian 平均中的奇数场乘积为零，所以 $`3n_g+n_\gamma`$ 必须为偶数，等价于 $`n_g+n_\gamma`$ 为偶数。因此

```math
G_{0,0}=1,\qquad G_{1,0}=G_{0,1}=0.
```

$`G_{0,0}=1`$ 对应空图。

### 2.2 对称因子的含义

笔记的定义是：**对称因子是保持图不变的对称群的元素个数**。更具体地说，允许交换同类内部顶点、相同内部线及自环的两端；带标签的固定外点必须逐个固定。

若某拓扑由 $`M_\Gamma`$ 个带标签的 Wick 收缩产生，其权重是

```math
\frac{M_\Gamma}{n_g!n_\gamma!(3!)^{n_g}} g^{n_g}\gamma^{n_\gamma} \int\prod_{\text{内部顶点 }v}d^4y_{v,E} \prod_{\text{线 }(ab)}\Delta(y_a-y_b) =\frac{g^{n_g}\gamma^{n_\gamma}}{S_\Gamma}\int\cdots.
```

所以

```math
S_\Gamma=\frac{n_g!n_\gamma!(3!)^{n_g}}{M_\Gamma}.
```

对于本节的无向标量多重图，也可把它写成

```math
S_\Gamma =|\operatorname{Aut}_v\Gamma| \prod_{a<b}m_{ab}! \prod_a2^{\ell_a}\ell_a!.
```

这里 $`m_{ab}`$ 是 $`a,b`$ 间平行线的条数，$`\ell_a`$ 是 $`a`$ 上的自环条数，$`\operatorname{Aut}_v`$ 表示保留顶点类型及外点标签的顶点置换群。此式也解释了为什么“翻转一个 tadpole”产生因子 $`2`$。

### 2.3 两个三次顶点的复习

六个场共有

```math
5!!=\frac{\binom62\binom42\binom22}{3!}=15
```

种完全配对：三条跨顶点线有 $`3!=6`$ 种，两个自环加一条桥线有 $`3\times3=9`$ 种。因此

```math
G_{2,0} =\frac{g^2}{12}\int d^4x_E\,d^4y_E\,\Delta(x-y)^3 +\frac{g^2}{8}\int d^4x_E\,d^4y_E\,\Delta(0)^2\Delta(x-y).
```

两类图的 $`S`$ 分别为 $`2!3!=12`$ 和 $`2\times2\times2=8`$。原稿第二项系数若读成 $`g/8`$，应校正为 $`g^2/8`$。

## 3. 四阶真空图及其对称因子

以下图组按从左到右、从上到下编号。每幅图下方也给出其对称因子。把一幅非连通图的全部分支一起看，它仍是一幅图。

### 3.1 $`G_{4,0}`$：四个三次顶点

G40 的八类真空图 

![图 37](./images/fig037.png)

共有三类非连通图与五类连通图：

| 编号 | 拓扑 | $`S`$ | 因子的来源 |
| --- | --- | --- | --- |
| 1 | 两个相同三线真空泡 | $`(2!3!)^2\times2!=288`$ | 两个分支各自的 $`S=12`$，再交换相同分支 |
| 2 | 三线泡与双 tadpole 桥图 | $`(2!3!)\times8=96`$ | 不同类型分支不能交换，无额外 $`2!`$ |
| 3 | 两个相同双 tadpole 桥图 | $`8^2\times2!=128`$ | 交换相同分支 |
| 4 | 四面体图 $`K_4`$ | $`4!=24`$ | 四个等价三次顶点的任意置换 |
| 5 | 两对平行线组成的方形 | $`2\times2\times2\times2=16`$ | 两对平行线各贡献 $`2`$，顶点对称群贡献 $`4`$ |
| 6 | 一个 tadpole 接到带双边的三角形 | $`2\times2\times2=8`$ | 自环翻转、双边交换、两个等价三角顶点交换 |
| 7 | 两端自环、中间双边的链 | $`2\times2\times2\times2=16`$ | 两个自环、双边、整条链的反向交换 |
| 8 | 三个自环分支接到中心顶点 | $`2^3\times3!=48`$ | 三个自环翻转和三个等价分支置换 |

为了把图与积分一一对应，定义

```math
\boxed{ d_{ij}:=\Delta(y_i-y_j),\qquad \delta:=\Delta(0), \qquad \int_{1\cdots r}:=\int\prod_{i=1}^r d^4y_{i,E}.}
```

按上表的一套顶点编号，可写成

```math
\begin{aligned} G_{4,0}=g^4\int_{1234}\Bigg[ &\frac{d_{12}^3d_{34}^3}{288} +\frac{\delta^2d_{12}^3d_{34}}{96} +\frac{\delta^4d_{12}d_{34}}{128}\\ &+\frac{d_{12}d_{13}d_{14}d_{23}d_{24}d_{34}}{24} +\frac{d_{12}^2d_{34}^2d_{13}d_{24}}{16}\\ &+\frac{\delta d_{12}d_{23}d_{24}d_{34}^2}{8} +\frac{\delta^2d_{12}d_{23}^2d_{34}}{16} +\frac{\delta^3d_{12}d_{13}d_{14}}{48} \Bigg]. \end{aligned}
```

积分变量是哑变量，整体重新命名不会改变结果。

### 3.2 $`G_{3,1}`$：三个三次顶点、一个源顶点

G31 的五类真空图 

![图 38](./images/fig038.png)

| 编号 | 拓扑 | $`S`$ |
| --- | --- | --- |
| 1 | 三线泡与源 tadpole 分支 | $`(2!3!)\times2=24`$ |
| 2 | 双 tadpole 桥图与源 tadpole 分支 | $`8\times2=16`$ |
| 3 | 源连接到带双边与末端自环的链 | $`2\times2=4`$ |
| 4 | 源连接到含两个 tadpole 分支的中心 | $`2\times2\times2=8`$ |
| 5 | 源连接到带双边的三角形 | $`2\times2=4`$ |

源顶点用 $`z`$ 表示，三个三次顶点用 $`y_1,y_2,y_3`$ 表示，$`d_{iz}:=\Delta(y_i-z)`$。则

```math
\begin{aligned} G_{3,1}=g^3\gamma\int_{123}\int d^4z_E\Bigg[ &\frac{\delta d_{12}^3d_{3z}}{24} +\frac{\delta^3d_{12}d_{3z}}{16} +\frac{\delta d_{12}d_{23}^2d_{3z}}{4}\\ &+\frac{\delta^2d_{12}d_{13}d_{1z}}{8} +\frac{d_{12}^2d_{13}d_{23}d_{3z}}{4} \Bigg]. \end{aligned}
```

这里没有交换源顶点和三次顶点的对称性，它们是不同类型的顶点。

### 3.3 $`G_{2,2}`$：两个三次顶点、两个源顶点

G22 的五类真空图 

![图 39](./images/fig039.png)

| 编号 | 拓扑 | $`S`$ |
| --- | --- | --- |
| 1 | 源—源线与三线泡 | $`2\times(2!3!)=24`$ |
| 2 | 源—源线与双 tadpole 桥图 | $`2\times8=16`$ |
| 3 | 两个相同源 tadpole 分支 | $`2^2\times2!=8`$ |
| 4 | 两个源分别接在双边的两端 | $`2\times2=4`$ |
| 5 | 两个源接到中心，中心连接一个 tadpole | $`2\times2=4`$ |

分别用 $`y_1,y_2`$ 表示三次顶点，$`z_1,z_2`$ 表示源顶点，可写成

```math
\begin{aligned} G_{2,2}=g^2\gamma^2\int_{12}\int d^4z_{1,E}\,d^4z_{2,E}\Bigg[ &\frac{d_{12}^3\Delta(z_1-z_2)}{24} +\frac{\delta^2d_{12}\Delta(z_1-z_2)}{16}\\ &+\frac{\delta^2\Delta(y_1-z_1)\Delta(y_2-z_2)}{8}\\ &+\frac{d_{12}^2\Delta(y_1-z_1)\Delta(y_2-z_2)}{4}\\ &+\frac{\delta d_{12}\Delta(y_1-z_1)\Delta(y_1-z_2)}{4} \Bigg]. \end{aligned}
```

### 3.4 $`G_{1,3}`$ 与 $`G_{0,4}`$

G13 和 G04 的真空图 

![图 40](./images/fig040.png)

$`G_{1,3}`$ 有两类：源—源线乘源 tadpole，$`S=2\times2=4`$；一个三次顶点连接三个源，$`S=3!=6`$。因此

```math
\begin{aligned} G_{1,3}=g\gamma^3\int d^4y_E\prod_{i=1}^3d^4z_{i,E}\Bigg[ &\frac{\delta\Delta(y-z_1)\Delta(z_2-z_3)}{4}\\ &+\frac{\Delta(y-z_1)\Delta(y-z_2)\Delta(y-z_3)}{6} \Bigg]. \end{aligned}
```

$`G_{0,4}`$ 是两条相同的源—源线，两个分支各有 $`S=2`$，再除以分支交换的 $`2!`$：

```math
G_{0,4} =\frac{\gamma^4}{2^2\,2!} \int\prod_{i=1}^4d^4z_{i,E}\, \Delta(z_1-z_2)\Delta(z_3-z_4),\qquad S=8.
```

## 4. 图的拓扑关系与独立圈数

笔记定义：

- $`N_0`$：顶点数，包含三次顶点、源顶点；若图有固定外点，外点也计入；

- $`N_1`$：线数；

- $`N_2`$：独立圈数；

- $`N_3`$：连通分支数。

空图的 $`N_3=0`$。两个互不连接的非空分支组成一幅图，其 $`N_3=2`$。非空连通图的 $`N_3=1`$，任意两个顶点之间存在路径。

一般图满足

```math
\boxed{N_0-N_1+N_2-N_3=0}, \qquad N_2=N_1-N_0+N_3.
```

推导如下：每个连通分支选一棵生成树，所有生成树合起来有 $`N_0-N_3`$ 条边。图中其余每条边相对生成森林增加一个独立圈，故

```math
N_2=N_1-(N_0-N_3).
```

这里“圈数”是独立圈数，不是肉眼能画出的闭合路径总数。例如两个顶点间有三条线时，三条线可以两两组成三个闭合路径，但只有两个独立圈。

笔记的例子是两个源连接到中心三次顶点，中心再连到含一个自环的三次顶点：$`N_0=4`$、$`N_1=4`$、$`N_2=1`$、$`N_3=1`$，因而

```math
4-4+1-1=0.
```

## 5. 连通真空图为什么指数化

令 $`C_1,C_2,C_3,\ldots`$ 表示各种**连通真空图的完整权重**，权重已经包含耦合常数、顶点积分、传播子和该连通图本身的 $`1/S`$。

例如可依次取源—源线、三线泡、双 tadpole 桥图等作为 $`C_i`$。任意真空图都能唯一分解成这些连通分支的并集。

若一幅真空图包含 $`n_i`$ 个类型为 $`i`$ 的相同分支，则这些分支互换不改变图，必须再除以 $`n_i!`$。其贡献为

```math
\prod_i\frac{C_i^{n_i}}{n_i!}.
```

对所有 $`n_i=0,1,2,\ldots`$ 求和：

```math
\begin{aligned} G &=\sum_{\{n_i\}}\prod_i\frac{C_i^{n_i}}{n_i!}\\ &=\prod_i\left(\sum_{n_i=0}^{\infty}\frac{C_i^{n_i}}{n_i!}\right)\\ &=\prod_i e^{C_i} =\boxed{\exp\left(\sum_iC_i\right)}. \end{aligned}
```

因此

```math
\boxed{\log G=\sum_{\text{连通真空图 }\Gamma}C_\Gamma}.
```

笔记举了三个相同源 tadpole 分支的例子：每个分支 $`S=2`$，三分支整体的对称因子为

```math
S=2^3\times3!=48.
```

三个相同分支的组合 

![图 41](./images/fig041.png)

这也与前面 $`G_{4,0}`$ 中两个相同三线泡额外出现的 $`2!`$ 完全一致。

## 6. 含外点的分子：固定点与内部顶点

展开

```math
\mathcal N^{(N)}(x_1,\ldots,x_N) =\sum_{n_g,n_\gamma=0}^{\infty} \mathcal N_{n_g,n_\gamma}^{(N)}(x_1,\ldots,x_N).
```

其中

```math
\mathcal N_{n_g,n_\gamma}^{(N)} =\frac{(g/3!)^{n_g}\gamma^{n_\gamma}}{n_g!n_\gamma!} \left\langle\phi(x_1)\cdots\phi(x_N) \left(\int d^4y_E\,\phi(y)^3\right)^{n_g} \left(\int d^4z_E\,\phi(z)\right)^{n_\gamma}\right\rangle_0.
```

这里的“外点”是关联函数中的固定位置 $`x_i`$，不对它积分。三次顶点和线性源顶点的坐标则要积分。图上的叉号虽然只有一条腿，仍是内部源顶点，不能与固定外点混为一谈。

非零项必须满足

```math
N+3n_g+n_\gamma\ \text{为偶数} \quad\Longleftrightarrow\quad N+n_g+n_\gamma\ \text{为偶数}.
```

因而一外点时，$`n_g+n_\gamma`$ 为奇数；二外点时，$`n_g+n_\gamma`$ 为偶数。

### 6.1 一外点的最低阶项

```math
\mathcal N_{0,0}^{(1)}(x)=0.
```

一个三次顶点有三种方法与固定外点相连，剩下两条腿形成 tadpole：

```math
\mathcal N_{1,0}^{(1)}(x) =\frac g2\int d^4y_E\,\Delta(x-y)\Delta(0).
```

一个源顶点与固定外点相连：

```math
\mathcal N_{0,1}^{(1)}(x) =\gamma\int d^4y_E\,\Delta(x-y).
```

前者 $`S=2`$，后者 $`S=1`$。后者不能通过“交换两端”再除以 $`2`$，因为固定外点与内部源不同，且 $`x`$ 必须固定。

一外点的最低阶图 

![图 42](./images/fig042.png)

奇偶性还给出

```math
\mathcal N_{2,0}^{(1)} =\mathcal N_{1,1}^{(1)} =\mathcal N_{0,2}^{(1)}=0.
```

## 7. 一外点分子的三阶图

为紧凑而清楚地保留全部积分，继续使用 $`\delta=\Delta(0)`$、$`d_{ij}=\Delta(y_i-y_j)`$，并记

```math
a_i:=\Delta(x-y_i),\qquad \int_{123}:=\int d^4y_{1,E}\,d^4y_{2,E}\,d^4y_{3,E}.
```

下列各行有三个内部顶点，全部都要积分；源和三次顶点分别是哪一个，将随公式注明。

### 7.1 $`\mathcal N_{3,0}^{(1)}(x)`$

三个三次顶点的一外点分子图 

![图 43](./images/fig043.png)

图 1、2 是带外点的 tadpole 分支分别乘三线真空泡、双 tadpole 真空泡；图 3、4、5 都含一个与外点相连的分支，依次是双 tadpole 分叉、带双边的三角形、双边加末端自环链。

```math
\begin{aligned} \mathcal N_{3,0}^{(1)}(x) =g^3\int_{123}\Bigg[ &\frac{\delta a_1d_{23}^3}{24} +\frac{\delta^3a_1d_{23}}{16} +\frac{\delta^2a_1d_{12}d_{13}}8\\ &+\frac{a_1d_{12}d_{13}d_{23}^2}{4} +\frac{\delta a_1d_{12}^2d_{23}}4 \Bigg]. \end{aligned}
```

其 $`S`$ 按图序为 $`24,16,8,4,4`$。原稿第二项若少写 $`g^3`$，应补齐；同一阶所有图都有三个三次顶点。

笔记特别强调第一个图的读法：$`y_1`$ 是与外点相连的三次顶点，它也要对四维位置积分；$`\Delta(y_1-y_1)`$ 对应自环，$`\Delta(y_2-y_3)^3`$ 对应与外点不连接的三线泡。

### 7.2 $`\mathcal N_{2,1}^{(1)}(x)`$

两个三次顶点一个源的一外点图 

![图 44](./images/fig044.png)

前两幅为外点—源分支乘真空泡，第三幅为外点 tadpole 分支乘源 tadpole 分支，后两幅没有独立真空泡。

用 $`y_1,y_2`$ 表示三次顶点，$`y_3`$ 表示源，重排哑变量后：

```math
\begin{aligned} \mathcal N_{2,1}^{(1)}(x) =g^2\gamma\int_{123}\Bigg[ &\frac{a_3d_{12}^3}{12} +\frac{\delta^2a_3d_{12}}8 +\frac{\delta^2a_1d_{23}}4\\ &+\frac{a_1d_{12}^2d_{23}}2 +\frac{\delta a_1d_{12}d_{13}}2 \Bigg]. \end{aligned}
```

其 $`S`$ 依次为 $`12,8,4,2,2`$。

### 7.3 $`\mathcal N_{1,2}^{(1)}(x)`$

一个三次顶点两个源的一外点图 

![图 45](./images/fig045.png)

$`y_1`$ 为三次顶点，$`y_2,y_3`$ 为源顶点：

```math
\mathcal N_{1,2}^{(1)}(x) =g\gamma^2\int_{123} \left[ \frac{\delta a_2d_{13}}2 +\frac{a_1d_{12}d_{13}}2 +\frac{\delta a_1d_{23}}4 \right].
```

图 1、3 有真空泡；图 2 的三条腿分别接外点和两个源，$`S=2`$ 来自两个源的互换。

### 7.4 $`\mathcal N_{0,3}^{(1)}(x)`$

三个源的一外点分子图 

![图 46](./images/fig046.png)

所有 $`y_i`$ 均为源顶点：

```math
\mathcal N_{0,3}^{(1)}(x) =\frac{\gamma^3}{2}\int_{123}a_1d_{23}.
```

它只有外点—源线乘源—源真空泡这一类，$`S=2`$ 来自真空泡两端的交换。

## 8. 真空泡如何从归一化关联函数中消去

把分子的一幅图分成两部分：一部分是所有包含至少一个外点的分支；另一部分是所有不含外点的连通真空泡。

令 $`A_J^{(N)}(x_1,\ldots,x_N)`$ 是第一部分的一种图形权重。它的每个连通分支都必须含外点，但整个 $`A_J^{(N)}`$ 可以非连通。这里的 $`A_J^{(N)}`$ 对应原稿在最后因式分解中写的 $`C_J^{(N)}`$；更换字母是为避免把它误认为“全图连通”。

于是

```math
\begin{aligned} \mathcal N^{(N)} &=\sum_J\sum_{\{n_i\}} A_J^{(N)}\prod_i\frac{C_i^{n_i}}{n_i!}\\ &=\left(\sum_JA_J^{(N)}\right) \exp\left(\sum_iC_i\right). \end{aligned}
```

分母恰好是 $`G=\exp(\sum_iC_i)`$，因此

```math
\boxed{ G_E^{(N)}(x_1,\ldots,x_N) =\frac{\mathcal N^{(N)}}G =\sum_JA_J^{(N)}(x_1,\ldots,x_N) }.
```

也就是：**求和所有没有独立真空泡的图。**

这一步并不保证所有外点属于同一个连通分支。例如一个二点函数中，分别连接到 $`x`$、$`y`$ 的两个一外点图组成非连通贡献，仍须保留。若还要得到连通二点函数，应进一步减去 $`\langle\phi(x)\rangle\langle\phi(y)\rangle`$。

对于一外点函数，没有真空泡的图必然整体连通，因为每个非空分支都要含这唯一一个外点。

## 9. 例子：归一化一外点函数

消去第 7 节中的真空泡后，保留下图中的八类低阶图。

归一化一外点函数的八类低阶图 

![图 47](./images/fig047.png)

```math
\begin{aligned} \langle\phi(x)\rangle ={}&\frac g2\int d^4y_E\,\Delta(x-y)\delta +\gamma\int d^4y_E\,\Delta(x-y)\\ &+g^3\int_{123} \left[ \frac{\delta a_1d_{12}^2d_{23}}4 +\frac{\delta^2a_1d_{12}d_{13}}8 +\frac{a_1d_{12}d_{13}d_{23}^2}4 \right]\\ &+g^2\gamma\int_{123} \left[ \frac{\delta a_1d_{12}d_{13}}2 +\frac{a_1d_{12}^2d_{23}}2 \right]\\ &+\frac{g\gamma^2}{2}\int_{123}a_1d_{12}d_{13} +\text{更高阶项}. \end{aligned}
```

此式不同耦合项中，$`y_i`$ 的顶点类型按对应图指定：$`g^3`$ 为三个三次顶点；$`g^2\gamma`$ 的 $`y_1,y_2`$ 为三次顶点，$`y_3`$ 为源；$`g\gamma^2`$ 的 $`y_1`$ 为三次顶点，其余为源。

原稿写出的链式三阶贡献应完整写为

```math
\frac{g^3}{4} \int d^4y_{1,E}\,d^4y_{2,E}\,d^4y_{3,E}\, \Delta(x-y_1)\Delta(y_1-y_2)^2 \Delta(y_2-y_3)\Delta(y_3-y_3).
```

这里不仅需要末端自环 $`\Delta(y_3-y_3)`$，也需要第三个内部顶点的积分 $`d^4y_{3,E}`$。

$`\Delta(0)`$ 在连续四维理论中通常有紫外发散，本节这些表达式理解为待正则化的微扰积分；保留 tadpole 符合原笔记没有作正规序的相互作用定义。

## 10. 例子：归一化二点函数

### 10.1 外点标签必须逐个固定

二点函数的两个外点为给定的 $`x,y`$。虽然最终标量编时关联函数对 $`x,y`$ 对称，但计算一幅图的对称因子时，不能交换这两个固定标签。

内部顶点坐标是积分哑变量，可以重新命名；相同类型内部顶点的对称置换只有在保持连接关系和外点标签时，才属于该图的对称群。

例如 $`x`$ 连接源、$`y`$ 连接 tadpole，与 $`x`$ 连接 tadpole、$`y`$ 连接源，是两个不同的带外点标签的贡献，都须计入。

### 10.2 自由项与二阶内部插入

当 $`N=2`$ 时，$`n_g+n_\gamma`$ 必须为偶数。最低项无内部插入：

```math
G_E^{(2)}(x,y)\big|_{g=\gamma=0}=\Delta(x-y).
```

有两个内部插入时，原笔记列出的七幅修正图，加上自由图，共八幅如下。

归一化二点函数的自由图和二阶修正 

![图 48](./images/fig048.png)

| 编号 | 阶数 | 图的内容 | $`S`$ |
| --- | --- | --- | --- |
| 1 | $`1`$ | 外点之间的自由传播线 | $`1`$ |
| 2 | $`g^2`$ | 外点接中心三次顶点，中心连接末端 tadpole | $`2`$ |
| 3 | $`g^2`$ | 两个三次顶点间的双传播线 | $`2`$ |
| 4 | $`g^2`$ | 两外点分别接一个 tadpole，两个分支不连通 | $`4`$ |
| 5 | $`g\gamma`$ | $`x`$ 接源、$`y`$ 接 tadpole | $`2`$ |
| 6 | $`g\gamma`$ | $`x`$ 接 tadpole、$`y`$ 接源 | $`2`$ |
| 7 | $`g\gamma`$ | 一个三次顶点同时连 $`x,y`$ 和一个源 | $`1`$ |
| 8 | $`\gamma^2`$ | $`x,y`$ 各接一个源，两个分支不连通 | $`1`$ |

相应的完整二阶表达式为

```math
\begin{aligned} G_E^{(2)}(x,y) ={}&\Delta(x-y)\\ &+\frac{g^2}{2}\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(y-z_1)\Delta(z_1-z_2)\delta\\ &+\frac{g^2}{2}\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(z_1-z_2)^2\Delta(z_2-y)\\ &+\frac{g^2}{4}\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(y-z_2)\delta^2\\ &+\frac{g\gamma}{2}\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(y-z_2)\delta\\ &+\frac{g\gamma}{2}\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(y-z_2)\delta\\ &+g\gamma\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(y-z_1)\Delta(z_1-z_2)\\ &+\gamma^2\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(y-z_2) +\text{更高阶项}. \end{aligned}
```

两行 $`g\gamma/2`$ 在源为常数、tadpole 平移不变时恰好写成相同的积分，但代表不同带标签图：前一行 $`z_1`$ 是源、$`z_2`$ 是三次顶点，后一行相反。它们可以合并成一个总系数为 $`g\gamma`$ 的项，不能漏掉其中一幅。

两个 tadpole 分支的图没有额外的“交换分支”因子 $`2!`$，因为一分支属于固定外点 $`x`$，另一分支属于固定外点 $`y`$。同理，两个外点各接一个源的图 $`S=1`$。

### 10.3 完整二点函数与连通二点函数

定义

```math
G_{E,c}^{(2)}(x,y) :=G_E^{(2)}(x,y)-\langle\phi(x)\rangle\langle\phi(y)\rangle.
```

将最低阶一外点函数相乘，恰好给出图 4、5、6、8。因而连通二点函数在这一阶保留图 1、2、3、7：

```math
\begin{aligned} G_{E,c}^{(2)}(x,y) ={}&\Delta(x-y)\\ &+\frac{g^2}{2}\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(y-z_1)\Delta(z_1-z_2)\delta\\ &+\frac{g^2}{2}\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(z_1-z_2)^2\Delta(z_2-y)\\ &+g\gamma\int d^4z_{1,E}\,d^4z_{2,E}\, \Delta(x-z_1)\Delta(y-z_1)\Delta(z_1-z_2) +\text{更高阶项}. \end{aligned}
```

这一步是对原稿“真空泡消去”结论的进一步解释，不是对完整二点函数中非连通图的删减。

## 11. 校对与原稿页码对应

| 原稿页码 | 整理内容 |
| --- | --- |
| 1–2 | 低阶回顾、路径积分、真空因子与对称因子的定义 |
| 3 | $`G_{4,0}`$ 的八类图及其对称因子 |
| 4 | $`G_{3,1}`$、$`G_{2,2}`$ 的五类图 |
| 5 | $`G_{1,3}`$、$`G_{0,4}`$；图的顶点、线、圈和分支数 |
| 6 | 连通真空图指数化与相同分支的阶乘 |
| 7 | 外点与内部点、奇偶性、一外点低阶项 |
| 8–9 | 一外点三阶分子、真空泡因式分解与消去 |
| 10–11 | 归一化一、二点函数举例，固定外点与内部积分点的区别 |

主要校正如下：

- $`G_{2,0}`$ 的两类图都应带 $`g^2`$；$`\mathcal N_{3,0}^{(1)}`$ 的所有图都应带 $`g^3`$。

- 三个内部顶点都要积分，补齐原稿三阶链图缺少的第三个积分，并保留末端自环传播子。

- 图的独立圈关系统一写成 $`N_0-N_1+N_2-N_3=0`$。

- “对称群”指保留顶点类型和固定外点标签的图对称，不能只按纸面图形能否旋转来判断。

- 真空泡抵消后，每个分支都含外点；多个外点间仍可有非连通贡献。完整关联函数与连通关联函数须区别。

- 图和公式中的 Euclidean 传播子与 Minkowski Feynman 传播子分开记号，避免测度、度规和 $`i\epsilon`$ 混用。

## 12. LaTeX 图源与语雀导入

图片来自同目录的 Feynman图_20261012.tex，使用 TikZ 明确指定顶点和边。独立图共 50 幅，正文重复使用的图汇成 13 个图组，编号顺序与各节表格对应。

导入语雀时，先导入本 Markdown，再上传 figures 目录中的相应 PNG 图片。相对图片路径用于本地预览，语雀上传后会改为其图片资源地址。LaTeX 源文件与 PDF 图集可留作修改和打印使用。
