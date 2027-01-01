# 12月23日笔记：Ward–Takahashi 恒等式、康普顿散射与标量 QED

在时间序乘积里对电流取散度，会发生什么？今天把同一个恒等式用两次。第一次把两个带电场放在**同一点**，两个接触项抵消，得到光子自能的横向性。第二次把它们放在**不同点**，两个接触项留下两个传播子之差，得到三点顶点与电子逆传播子之间的关系。接下来用完整顶点组织康普顿散射，再看带电粒子换成标量后，为什么树级就多出一张图。

| 手稿 | 课堂内容 | 对应位置 |
| --- | --- | --- |
| 第 1 页 | 一般恒等式、旋量 QED 的整体相位变换 | §1，为什么可取 $`K^\mu=0`$ |
| 第 2 页 | Grassmann 左导数与 Noether 流 | §2，什么时候才需要分部积分 |
| 第 2—4 页 | 同点插入、电流关联函数、光子自能 | §3，方框里的图及其重排 |
| 第 5—6 页 | 异点插入、位置空间卷积、截腿 | §4—5，两个接触项的傅里叶变换 |
| 第 7—8 页 | 康普顿散射的完整振幅 | §6，为什么要单列四点顶点 |
| 第 8—9 页 | 标量 QED 拉氏量、传播子及三类顶点 | §7—8，为什么引入 $`m_\gamma`$ |
| 第 9—10 页 | 复标量圈、接触图及对称因子 | §9，补算两图相加后的横向性 |

按手稿顺序整理。合并讲义第 225—228 页式 (1)—(22) 对应前两条恒等式，第 211、215—216 页给出外线约定和红外调节。另参考檀老师笔记第 117—118 页用完整传播子与完整顶点组织振幅的方法。页码均为 PDF 页码。标为“问题”和“补充”的段落展开课堂略写的步骤。

## 0　约定与读图

采用自然单位和 $`(-+++)`$ 度规。重复的 Lorentz 指标与旋量指标分别求和。用 $`C^\mu`$ 表示讲义的 Clifford 矩阵。

```math
\begin{aligned} p\cdot x&=-p^0x^0+\mathbf p\cdot\mathbf x,\qquad \partial^2=\partial_\mu\partial^\mu,\\ \{C^\mu,C^\nu\}&=2g^{\mu\nu}\mathbf 1,\qquad \not\!p=p_\mu C^\mu,\qquad \bar\Psi=\Psi^\dagger iC^0 . \end{aligned}
```

电子在壳时 $`p^2=-m^2`$，实光子满足 $`k^2=0`$。相位变换的无穷小常数写成 $`\varepsilon`$，传播子处方用 $`-i\epsilon`$，光子极化带有螺旋度下标 $`\varepsilon_{\lambda\mu}`$。$`\mathrm T`$ 表示时间排序，$`\mathcal T`$ 表示去掉总动量守恒因子后的散射振幅。

沿用讲义把 $`i`$ 放进测度的约定，记

```math
\int_x\equiv\int i\,d^4x,\qquad \int[dp]\equiv\int\frac{-i\,d^4p}{(2\pi)^4},\qquad \delta_4(x)=\delta^{(4)}(x).
```

因此 $`\int_x e^{iq\cdot x}=i(2\pi)^4\delta_4(q)`$，且 $`\int[dp]\,e^{ip\cdot x}=-i\delta_4(x)`$。这两个 $`i`$ 在第 6 页的计算里都要保留。

- **实线**表示电子，**有向虚线**表示复标量，**波浪线**表示光子。箭头画在线段中间。光子箭头只标动量方向。

- 自由费米子传播子 $`\widehat S`$ 画单实线，完整费米子传播子 $`\widehat{\mathbb{S}}`$ 画双实线。光子的单波浪线和双波浪线分别记为 $`\widehat\Delta_0`$、$`\widehat\Delta`$。已截腿的外线只给出外态或指标。

- 黑色实点表示局域插入或基本顶点。斜纹圆表示指定外腿的单粒子不可约图之和，简称 1PI。圆内标 $`\Pi`$ 时表示光子自能。方框表示按外部条件作所有允许的连接，暂不要求不可约。

### 自由费米子传播子与完整费米子传播子

![图 105](./images/fig105.png)

**读图示例　双实线表示一条完整费米子传播线。** 沿箭头只传递一份四动量 $`p`$。斜纹圆 $`\Sigma`$ 是截去两条费米子外腿的 1PI 自能，每两个自能之间用一条自由传播子连接。

```math
\begin{aligned} S(x-y)&=\langle0|\mathrm T\Psi(x)\bar\Psi(y)|0\rangle_0,\\ \mathbb{S}(x-y)&=\langle0|\mathrm T\Psi(x)\bar\Psi(y)|0\rangle,\\ \widehat S(p)&=\frac{m-i\not\!p}{p^2+m^2-i\epsilon}. \end{aligned}
```

下标 $`0`$ 表示自由理论的真空关联函数。帽子只表示傅里叶变换，区分自由与完整的是字母 $`S`$ 和 $`\mathbb{S}`$。省略相同的动量自变量，图中的 Dyson 展开为

```math
\begin{aligned} \widehat{\mathbb{S}} &=\widehat S+\widehat S\Sigma\widehat S +\widehat S\Sigma\widehat S\Sigma\widehat S+\cdots\\ &=\widehat S+\widehat S\Sigma\widehat{\mathbb{S}},\\ \widehat{\mathbb{S}}^{-1}(p)&=\widehat S^{-1}(p)-\Sigma(p). \end{aligned}
```

例如图 4 的双实线已经包含所有自能插入。若把它展开到固定阶数，就应像图 3 下排那样画单实线并显式画出相应的圈图。若保留双实线，再把同一自能插入另外相加，就会重复计数。

## 1　从一般的 Ward–Takahashi 恒等式到旋量 QED　手稿第 1 页

### 1.1　回顾标量场的情形

设一组场在连续无穷小变换下满足

```math
\begin{aligned} \varphi_a(x)&\longrightarrow\varphi_a(x)+\delta\varphi_a(x),\\ \mathcal L(x)&\longrightarrow\mathcal L(x)+\partial_\mu K^\mu(x). \end{aligned}
```

在适当边界条件下，全散度给作用量的改变量为零。记 $`\pi_a^\mu=\partial\mathcal L/\partial(\partial_\mu\varphi_a)`$。把拉氏量的变分用乘积法则展开，

```math
\begin{aligned} \delta\mathcal L &=\frac{\partial\mathcal L}{\partial\varphi_a}\delta\varphi_a +\pi_a^\mu\partial_\mu\delta\varphi_a\\ &=\left(\frac{\partial\mathcal L}{\partial\varphi_a} -\partial_\mu\pi_a^\mu\right)\delta\varphi_a +\partial_\mu(\pi_a^\mu\delta\varphi_a). \end{aligned}
```

在经典运动方程成立时，括号为零。与 $`\delta\mathcal L=\partial_\mu K^\mu`$ 比较，得到 Noether 流

```math
\boxed{j^\mu=\delta\varphi_a \frac{\partial\mathcal L}{\partial(\partial_\mu\varphi_a)}-K^\mu}, \qquad \partial_\mu j^\mu=0.
```

量子理论中令 $`\mathcal O=\varphi_{a_1}(x_1)\cdots\varphi_{a_n}(x_n)`$，$`\mathcal O_j^\delta`$ 表示只把第 $`j`$ 个场换成它的变分，其余场的先后次序不动。下文 $`\langle\cdots\rangle=\langle0|\cdots|0\rangle`$。手稿首式为

```math
\boxed{ -i\partial_\mu^x\langle\mathrm T j^\mu(x)\mathcal O\rangle +\sum_{j=1}^n\delta_4(x-x_j) \langle\mathrm T\mathcal O_j^\delta\rangle=0 . }
```

这里 $`\partial_\mu^x`$ 作用在整个时间序关联函数上。时间排序中的阶跃函数也会被微分，因而 $`x`$ 与某个插入点重合时会留下接触项。远离所有插入点，右边的局域贡献全部消失。

### 1.2　旋量场和规范场

```math
\begin{aligned} \mathcal L&=-\bar\Psi(C^\mu\partial_\mu+m)\Psi -\frac14F_{\mu\nu}F^{\mu\nu} +A_\mu\bar\Psi\,ieC^\mu\Psi,\\ F_{\mu\nu}&=\partial_\mu A_\nu-\partial_\nu A_\mu . \end{aligned}
```

考虑整体 $`U(1)`$ 变换，$`\varepsilon`$ 与时空点无关，

```math
\begin{aligned} \Psi&\longrightarrow e^{-ie\varepsilon}\Psi, &\delta\Psi&=-ie\varepsilon\Psi,\\ \bar\Psi&\longrightarrow e^{ie\varepsilon}\bar\Psi, &\delta\bar\Psi&=+ie\varepsilon\bar\Psi,\\ A_\mu&\longrightarrow A_\mu, &\delta A_\mu&=0 . \end{aligned}
```

### 1.3　问题一　为什么这里可以取 $`K^\mu=0`$？

$`K^\mu`$** 记录拉氏量在对称变换下多出的边界项。这里拉氏量在每一个时空点都保持原值，选零就已经满足定义。** 最值得检查的是带导数的一项。

```math
\begin{aligned} \delta(-\bar\Psi C^\mu\partial_\mu\Psi) &=-ie\varepsilon\bar\Psi C^\mu\partial_\mu\Psi +ie\bar\Psi C^\mu\partial_\mu(\varepsilon\Psi)\\ &=ie(\partial_\mu\varepsilon)\bar\Psi C^\mu\Psi=0 . \end{aligned}
```

质量项中两个场的相位抵消。相互作用项中 $`A_\mu`$ 不变，$`\bar\Psi`$ 和 $`\Psi`$ 的相位也抵消。Maxwell 项只含 $`A_\mu`$ 及其导数，故变分同样为零。全过程没有使用运动方程。

```math
\delta\mathcal L=0=\partial_\mu 0, \qquad \boxed{\text{可选 }K^\mu=0}.
```

从 $`\partial_\mu K^\mu=0`$ 单独推不出 $`K^\mu`$ 唯一为零。例如 $`K^\mu`$ 加上 $`\partial_\nu B^{\nu\mu}`$，只要 $`B^{\nu\mu}=-B^{\mu\nu}`$，散度就不变。这也解释了为什么 Noether 流可相差一个恒等守恒的改进项。$`K^\mu=0`$** 仍然允许非零的电流**，电流来自 $`\delta\Psi`$ 乘上动能项的导数。

## 2　Noether 流中的两个负号　手稿第 1—2 页

### 2.1　逐个分量取 Grassmann 左导数

将动能项写开，

```math
\begin{aligned} \mathcal L={}&-(\bar\Psi C^\nu)_\beta\,\partial_\nu\Psi_\beta -m\bar\Psi_\beta\Psi_\beta\\ &-\frac14F_{\rho\sigma}F^{\rho\sigma} +ieA_\nu\bar\Psi C^\nu\Psi . \end{aligned}
```

把变分放左侧，系数用左导数求。此时

```math
\begin{aligned} j^\mu={}&\delta\Psi_\alpha \frac{\partial^L\mathcal L}{\partial(\partial_\mu\Psi_\alpha)} +\delta\bar\Psi_\alpha \frac{\partial^L\mathcal L}{\partial(\partial_\mu\bar\Psi_\alpha)} +\delta A_\nu\frac{\partial\mathcal L}{\partial(\partial_\mu A_\nu)}. \end{aligned}
```

最后一项消失是因为 $`\delta A_\nu=0`$。中间一项消失是因为选用的拉氏量里没有 $`\partial_\mu\bar\Psi_\alpha`$，尽管 $`\delta\bar\Psi_\alpha`$ 本身不为零。

记 $`D_{\mu\alpha}=\partial^L/\partial(\partial_\mu\Psi_\alpha)`$，$`B_\beta^\nu=(\bar\Psi C^\nu)_\beta`$。$`D_{\mu\alpha}`$ 与 $`B_\beta^\nu`$ 都是 Grassmann 奇的。左导数越过一个奇变量会产生负号。按手稿红字处逐行算得

```math
\begin{aligned} D_{\mu\alpha}[-B_\beta^\nu\partial_\nu\Psi_\beta] &=-(D_{\mu\alpha}B_\beta^\nu)\partial_\nu\Psi_\beta +B_\beta^\nu D_{\mu\alpha}(\partial_\nu\Psi_\beta)\\ &=0+B_\beta^\nu\delta^\mu_\nu\delta_{\alpha\beta}\\ &=(\bar\Psi C^\mu)_\alpha . \end{aligned}
```

代回后再将两个奇变量交换一次，

```math
\begin{aligned} j^\mu &=(-ie\varepsilon\Psi_\alpha)(\bar\Psi C^\mu)_\alpha +(ie\varepsilon\bar\Psi_\alpha)\,0\\ &=+ie\varepsilon(\bar\Psi C^\mu)_\alpha\Psi_\alpha =ie\varepsilon\bar\Psi C^\mu\Psi . \end{aligned}
```

第一处负号来自奇导数越过 $`\bar\Psi`$，第二处来自把 $`\Psi`$ 移到 $`\bar\Psi`$ 右边。讲义讨论算符重排时还允许一个与 $`x`$ 无关的常数，其导数为零。取真空电流为零，除去共同参数后记

```math
\boxed{J^\mu\equiv j^\mu/\varepsilon=ie\bar\Psi C^\mu\Psi}, \quad \Delta\Psi=-ie\Psi,\qquad \Delta\bar\Psi=ie\bar\Psi .
```

这里 $`\Delta\varphi=\delta\varphi/\varepsilon`$ 表示单位参数的变分，后文带动量的 $`\widehat\Delta_0(k)`$ 表示传播子。

### 2.2　问题二　为什么不用分部积分？如果先做了会怎样？

**此处求的是拉氏量对场梯度的局部偏导。** 在固定的 $`x`$ 处把 $`\Psi,\bar\Psi,\partial_\nu\Psi,\partial_\nu\bar\Psi`$ 当作独立自变量，问哪一项含有 $`\partial_\mu\Psi_\alpha`$。因此直接得到两个 Kronecker 符号。$`\partial^L/\partial(\partial_\mu\Psi_\alpha)`$ 没有对坐标 $`x`$ 求导的作用。

若改为求作用量对 $`\Psi`$ 的泛函导数，取紧支撑变分，才会遇到

```math
-\int d^4x\,(\bar\Psi C^\mu)\partial_\mu\delta\Psi =\int d^4x\,(\partial_\mu\bar\Psi)C^\mu\delta\Psi .
```

这里通过分部积分把导数从 $`\delta\Psi`$ 上移走，以读出运动方程。时空导数是 Grassmann 偶的，这一步的负号由通常的分部积分产生。

**验算一遍。** 如果一开始就把动能项改写为

```math
-\bar\Psi C^\mu\partial_\mu\Psi =(\partial_\mu\bar\Psi)C^\mu\Psi -\partial_\mu(\bar\Psi C^\mu\Psi),
```

在作用量中略去边界项，新的 $`\mathcal L'`$ 只含 $`\partial_\mu\bar\Psi`$。被略去的双线性量在整体变换下不变，仍可取 $`K'^\mu=0`$。这次得到

```math
\begin{aligned} \frac{\partial^L\mathcal L'}{\partial(\partial_\mu\Psi_\alpha)} &=0,\qquad \frac{\partial^L\mathcal L'}{\partial(\partial_\mu\bar\Psi_\alpha)} =(C^\mu\Psi)_\alpha,\\ j'^\mu&=(ie\varepsilon\bar\Psi_\alpha)(C^\mu\Psi)_\alpha =ie\varepsilon\bar\Psi C^\mu\Psi . \end{aligned}
```

两种写法给出同一个流。若同时取两种动能写法的平均，两项各贡献一半。不能把两个不同拉氏量里各自非零的项直接相加。

### 2.3　补充　分部积分在推导恒等式时出现在哪里？

让相位参数暂时变成检验函数 $`a(x)`$，仍固定 $`A_\mu`$。这一步用的是路径积分换元。由 §1.3 未置零的那一行，

```math
\delta\mathcal L=J^\mu\partial_\mu a,\qquad \delta S=\int d^4x\,J^\mu\partial_\mu a =-\int d^4x\,a\,\partial_\mu J^\mu .
```

这里没有同时变换 $`A_\mu`$ 去抵消梯度项。对无反常的矢量相位变换，测度不变。把 $`\mathcal O`$ 第 $`j`$ 个场换成 $`\Delta\varphi_{a_j}`$ 记作 $`\mathcal O_j^\Delta`$，于是

```math
\begin{aligned} 0&=\langle\mathrm T(i\delta S\,\mathcal O+\delta\mathcal O)\rangle\\ &=\int d^4x\,a(x)\Big[ -i\partial_\mu^x\langle\mathrm T J^\mu(x)\mathcal O\rangle\\ &\hspace{32mm}+\sum_j\delta_4(x-x_j) \langle\mathrm T\mathcal O_j^\Delta\rangle\Big]. \end{aligned}
```

$`a(x)`$ 任意，方括号作为分布恒为零。下面只需改变插入的两个场，就能得到两种不同的结论。

## 3　同点插入与光子自能的横向性　手稿第 2—4 页

### 3.1　为什么最后两项恰好抵消？

取 $`n=2`$，按手稿的顺序令 $`\varphi_{a_1}(x_1)=\bar\Psi_\alpha(y)`$，$`\varphi_{a_2}(x_2)=\Psi_\beta(y)`$。令 $`B_{\alpha\beta}(y)=\bar\Psi_\alpha(y)\Psi_\beta(y)`$，先不收缩旋量指标。

```math
\begin{aligned} 0={}&-i\partial_\mu^x \langle\mathrm T J^\mu(x)B_{\alpha\beta}(y)\rangle\\ &+\delta_4(x-y)\langle\mathrm T(\Delta\bar\Psi_\alpha(y))\Psi_\beta(y)\rangle\\ &+\delta_4(x-y)\langle\mathrm T\bar\Psi_\alpha(y)(\Delta\Psi_\beta(y))\rangle . \end{aligned}
```

第二项为 $`+ie\delta_4(x-y)\langle\mathrm T B_{\alpha\beta}(y)\rangle`$，第三项为 $`-ie\delta_4(x-y)\langle\mathrm T B_{\alpha\beta}(y)\rangle`$。两者的场顺序相同，支撑点也相同，故逐项抵消。物理上，两个相反的相位在同一点构成一个中性局域算符。

```math
\partial_\mu^x \langle\mathrm T J^\mu(x)\bar\Psi_\alpha(y)\Psi_\beta(y)\rangle=0 .
```

乘以 $`ie(C^\nu)_{\alpha\beta}`$ 并求和，利用 $`ie\bar\Psi_\alpha(C^\nu)_{\alpha\beta}\Psi_\beta=J^\nu`$，得到

```math
\boxed{\partial_\mu^x\langle\mathrm T J^\mu(x)J^\nu(y)\rangle=0 .}
```

同点复合算符在保持矢量 Ward 恒等式的正则化下定义。这里的“同点”指 $`\bar\Psi`$ 和 $`\Psi`$ 都在 $`y`$，电流插入的位置 $`x`$ 仍然独立。

### 3.2　方框里有什么？

$`J^\mu(x)J^\nu(y)`$ 含四个费米场。$`x`$ 和 $`y`$ 各带一个 $`ieC`$，各伸出一进一出两条费米线。把剩余场用 Wick 定理作一切允许的连接，真空泡由归一化分母消去，且 $`\langle J^\mu\rangle=0`$。

两个电流插入和方框中四种代表性连接 

![图 106](./images/fig106.png)

**图 1　手稿第 3—4 页的方框。** 最外两段短波浪线只标明电流插入，外侧光子传播子已经截去。上排右侧的圈内光子和下排两圈之间的光子都是内线。图中列举不同阶的代表图，同阶还可有其他连接。

上排的费米圈，即使切断其中一条内线，两个电流仍有路径相连。下排若切断中间的光子线，左右两块立刻分离。沿这些能把两端分开的光子线切开，就把图唯一地拆成一串光子自能块。每块内所有 1PI 两点图的和记为 $`\Pi^{\mu\nu}`$。

自能块由自由光子传播子依次连接 

![图 107](./images/fig107.png)

**图 2　从单块到多块。** 每个圆有两条光子腿。相邻两圆之间是单波浪线 $`\widehat\Delta_{0,\rho\sigma}`$，动量均为 $`k`$。三块图的两条内线有各自独立的求和指标。这里从一个 $`\Pi`$ 开始，纯自由传播子项属于完整光子传播子的展开。

### 3.3　从一整串图的横向性推出单个 1PI 核的横向性

对 $`x-y`$ 作傅里叶变换，$`\partial_\mu^x`$ 给出一个与 $`k_\mu`$ 成正比的因子。去掉共同常数，讲义式 (14) 展开为

```math
\begin{aligned} 0=k_\mu\big[&\Pi^{\mu\nu} +\Pi^{\mu\rho}\widehat\Delta_{0,\rho\sigma}\Pi^{\sigma\nu}\\ &+\Pi^{\mu\rho_1}\widehat\Delta_{0,\rho_1\sigma_1} \Pi^{\sigma_1\rho_2}\widehat\Delta_{0,\rho_2\sigma_2} \Pi^{\sigma_2\nu}+\cdots\big]. \end{aligned}
```

每个因子都取在同一动量 $`k`$。把最左侧的 $`\Pi`$ 提出来，定义手稿标星的矩阵

```math
\begin{aligned} 0&=k_\mu\Pi^{\mu\rho}M_\rho{}^\nu,\\ M_\rho{}^\nu&=\delta_\rho{}^\nu+ \widehat\Delta_{0,\rho\sigma}\Pi^{\sigma\nu} +(\widehat\Delta_0\Pi\widehat\Delta_0\Pi)_\rho{}^\nu+\cdots . \end{aligned}
```

为何可以从右边消去 $`M`$？令 $`X=\widehat\Delta_0\Pi`$。它从 $`e^2`$ 阶开始，$`M`$ 的零阶就是单位阵。即使不讨论数值级数在极点附近是否收敛，也能按微扰阶数相乘，

```math
(I+X+X^2+\cdots)(I-X) =I+(X-X)+(X^2-X^2)+\cdots=I .
```

故在一般离壳动量处右乘 $`I-X`$ 即可。对另一端的电流重复同样的论证，

```math
\boxed{k_\mu\Pi^{\mu\nu}(k)=0,\qquad \Pi^{\mu\nu}(k)k_\nu=0 .}
```

还可以按阶检查。$`e^2`$ 阶只有 $`k_\mu\Pi_{[2]}^{\mu\nu}=0`$。$`e^4`$ 阶除 $`k_\mu\Pi_{[4]}^{\mu\nu}`$ 外，还有 $`k_\mu(\Pi_{[2]}\widehat\Delta_0\Pi_{[2]})^{\mu\nu}`$，后者的首因子已为零。于是四阶的 1PI 图之和也横向。这个论证约束的是各阶的和，§9 就会看到单张图不横向的例子。

### 3.4　补充　与前一次真空极化计算的联系

Lorentz 协变性给出 $`\Pi^{\mu\nu}=A(k^2)g^{\mu\nu}+B(k^2)k^\mu k^\nu`$。收缩后有 $`[A(k^2)+k^2B(k^2)]k^\nu=0`$。令 $`\Pi(k^2)=-B(k^2)`$，

```math
\Pi^{\mu\nu}(k)=(k^2g^{\mu\nu}-k^\mu k^\nu)\Pi(k^2).
```

因此自由光子传播子中与 $`k_\rho k_\sigma`$ 成正比的规范项，一碰到 $`\Pi`$ 就消失。这里的横向性是四维指标与 $`k`$ 正交。若进一步要求光子物理极点的留数归一化，才另有在壳重整化条件 $`\Pi_{\mathrm R}(0)=0`$。

## 4　异点插入与完整三点函数　手稿第 5 页

### 4.1　接触项留在两个不同的位置

现在取 $`\varphi_{a_1}(x_1)=\Psi_\alpha(y)`$，$`\varphi_{a_2}(x_2)=\bar\Psi_\beta(z)`$。按这个次序定义

```math
\begin{aligned} \mathbb{S}_{\alpha\beta}(y-z) &=\langle\mathrm T\Psi_\alpha(y)\bar\Psi_\beta(z)\rangle,\\ G^\mu_{\alpha\beta}(x;y,z) &=\langle\mathrm T J^\mu(x)\Psi_\alpha(y)\bar\Psi_\beta(z)\rangle . \end{aligned}
```

代入一般恒等式，

```math
\begin{aligned} 0={}&-i\partial_\mu^xG^\mu_{\alpha\beta} -ie\delta_4(x-y)\mathbb{S}_{\alpha\beta}(y-z)\\ &+ie\delta_4(x-z)\mathbb{S}_{\alpha\beta}(y-z). \end{aligned}
```

整理得讲义式 (17)，

```math
\boxed{\partial_\mu^xG^\mu_{\alpha\beta} =e[\delta_4(x-z)-\delta_4(x-y)]\mathbb{S}_{\alpha\beta}(y-z).}
```

用任意函数 $`a(x)`$ 对右边积分，结果是 $`e[a(z)-a(y)]\mathbb{S}_{\alpha\beta}`$。常数 $`a`$ 看见的总电荷变化为零，但一个只在 $`z`$ 附近非零的 $`a`$ 能分辨两个端点。这正是局部恒等式比总电荷守恒多给出的信息。

### 4.2　从图读出位置空间卷积

电流插入的散度与完整电子传播子、三点顶点及一圈展开 

![图 108](./images/fig108.png)

**图 3　从 **$`z`$** 入射，从 **$`y`$** 出射。** 左上方框包含所有连接。取散度后，右上两条双实线是完整电子传播子，中间斜纹圆有两条电子腿和一条电流腿。下排的每段单实线均用自由传播子 $`\widehat S`$。将右上图展开至 $`e^3`$，两张外腿自能来自 $`\widehat{\mathbb{S}}`$，跨过插入点的内光子属于 $`V^\mu`$。其余项从 $`e^5`$ 开始，图中省去相应反项的单独标记。

**为什么要在取散度后写等号？** 如果电流先接到一个费米圈，再由一条光子线接到外部电子线上，该图在电流一侧含有 §3 的横向两点核。用 $`k_\mu`$ 收缩它即为零。因此在计算散度时可以只保留图 3 右上的结构。未收缩的完整电流关联函数还可含这类横向贡献。

设 $`w_1`$ 是顶点核通向 $`y`$ 的端点，$`w_2`$ 是它接收 $`z`$ 来线的端点。把中间顶点的旋量指标写成 $`a,b`$，手稿第 5 页末行补全为

```math
\begin{aligned} \partial_\mu^x G^\mu_{\alpha\beta}(x;y,z) ={}&\partial_\mu^x\int_{w_1}\int_{w_2} \mathbb{S}_{\alpha a}(y-w_1)\\ &\quad\times W^\mu_{ab}(w_1,w_2,x)\mathbb{S}_{b\beta}(w_2-z). \end{aligned}
```

这里 $`W^\mu`$ 是截腿三点顶点的位置空间表示。由于平移不变性，它只依赖两个独立坐标差，

```math
\begin{aligned} W^\mu_{ab}(w_1,w_2,x) ={}&\int[dP']\int[dP]\,V^\mu_{ab}(P',P)\\ &\times e^{iP'\cdot(w_1-x)+iP\cdot(x-w_2)} . \end{aligned}
```

树级 $`V_0^\mu=ieC^\mu`$ 与动量无关。做完两个积分得到 $`(-i)^2\delta_4(w_1-x)\delta_4(x-w_2)ieC^\mu`$，再与两份位置测度相乘，两个端点都被固定在 $`x`$。若两侧也取自由传播子，就得到树图 $`S(y-x)ieC^\mu S(x-z)`$。

## 5　傅里叶变换与截去电子外腿　手稿第 6 页

### 5.1　先消去 $`w_1,w_2`$

令光子动量 $`k`$ 流入顶点，电子流入动量为 $`p`$，流出为 $`p'`$。按讲义取

```math
\begin{aligned} \widehat{\mathbb{S}}(p)&=\int_y e^{-ip\cdot y}\mathbb{S}(y),\qquad \mathbb{S}(r)=\int[dP]\,e^{iP\cdot r}\widehat{\mathbb{S}}(P),\\ \mathscr F[H]&=\int_x\int_y\int_z e^{ik\cdot x-ip'\cdot y+ip\cdot z}H(x;y,z). \end{aligned}
```

手稿在这里写了 Euclidean Fourier transformation。以下直接按讲义式 (18)—(20) 保留四维内积和 $`i\,d^4x`$ 测度，推导只用傅里叶变换与平移不变性，无需另作 Wick 转动。

将两个 $`\mathbb{S}`$ 的积分变量分别记为 $`r',r`$。与 $`w_1,w_2`$ 有关的指数合成

```math
e^{i(P'-r')\cdot w_1+i(r-P)\cdot w_2}.
```

积分得到 $`i(2\pi)^4\delta_4(P'-r')`$ 和 $`i(2\pi)^4\delta_4(r-P)`$，恰好与 $`[dr']`$、$`[dr]`$ 中的系数配对。消去 $`r',r`$ 后，散度作用在

```math
\int[dP']\int[dP]\, e^{iP'\cdot y-iP\cdot z-i(P'-P)\cdot x} \widehat{\mathbb{S}}(P')V^\mu(P',P)\widehat{\mathbb{S}}(P)
```

上。对 $`x`$ 微分给出 $`-i(P'-P)_\mu`$。再做外部的 $`y,z`$ 积分，分别固定 $`P'=p'`$ 和 $`P=p`$。最后

```math
\begin{aligned} &-i(p'-p)_\mu\int_x e^{i(k+p-p')\cdot x}\\ &\qquad=(p'-p)_\mu(2\pi)^4\delta_4(k+p-p') . \end{aligned}
```

在这个 $`\delta`$ 函数的支撑上 $`p'-p=k`$。记 $`\mathcal D=(2\pi)^4\delta_4(k+p-p')`$，于是

```math
\mathscr F[\partial_\mu^x G^\mu] =\mathcal D\,k_\mu\widehat{\mathbb{S}}(p')V^\mu(p',p)\widehat{\mathbb{S}}(p).
```

### 5.2　右边为什么是 $`\widehat{\mathbb{S}}(p)-\widehat{\mathbb{S}}(p')`$？

对第一个接触项 $`-e\delta_4(x-y)\mathbb{S}(y-z)`$，先令 $`x=y`$，因 $`\int_x`$ 带一个 $`i`$，系数变成 $`-ie`$。随后令 $`r=y-z`$，保留 $`y`$ 作整体平移变量，

```math
\begin{aligned} I_y&=-ie\int_y\int_z e^{i(k-p')\cdot y+ip\cdot z}\mathbb{S}(y-z)\\ &=-ie\int_y e^{i(k+p-p')\cdot y} \int_r e^{-ip\cdot r}\mathbb{S}(r)\\ &=(-ie)i\mathcal D\,\widehat{\mathbb{S}}(p) =+e\mathcal D\,\widehat{\mathbb{S}}(p). \end{aligned}
```

对 $`+e\delta_4(x-z)\mathbb{S}(y-z)`$ 则令 $`x=z`$，保留 $`z`$ 作整体平移变量，

```math
\begin{aligned} I_z&=+ie\int_y\int_z e^{-ip'\cdot y+i(k+p)\cdot z}\mathbb{S}(y-z)\\ &=+ie\int_z e^{i(k+p-p')\cdot z} \int_r e^{-ip'\cdot r}\mathbb{S}(r)\\ &=(+ie)i\mathcal D\,\widehat{\mathbb{S}}(p') =-e\mathcal D\,\widehat{\mathbb{S}}(p'). \end{aligned}
```

两个接触项在变换后都获得 $`i^2=-1`$。比较共同动量守恒分布的系数，

```math
k_\mu\widehat{\mathbb{S}}(p')V^\mu(p',p)\widehat{\mathbb{S}}(p) =e[\widehat{\mathbb{S}}(p)-\widehat{\mathbb{S}}(p')] .
```

### 5.3　左右分别乘逆传播子

先在一般离壳动量处计算。左乘 $`\widehat{\mathbb{S}}^{-1}(p')`$，右乘 $`\widehat{\mathbb{S}}^{-1}(p)`$。矩阵顺序不能随意调换，

```math
\begin{aligned} k_\mu V^\mu ={}&e\widehat{\mathbb{S}}^{-1}(p')\widehat{\mathbb{S}}(p)\widehat{\mathbb{S}}^{-1}(p)\\ &-e\widehat{\mathbb{S}}^{-1}(p')\widehat{\mathbb{S}}(p')\widehat{\mathbb{S}}^{-1}(p) . \end{aligned}
```

故手稿方框内的第二条 Ward–Takahashi 恒等式为

```math
\boxed{(p'-p)_\mu V^\mu(p',p) =e[\widehat{\mathbb{S}}^{-1}(p')-\widehat{\mathbb{S}}^{-1}(p)] .}
```

这是完整三点顶点与完整电子传播子之间的精确关系。改变 $`R_\xi`$ 规范中的 $`\xi`$，两边的离壳函数一般都改变，等式仍成立。

### 5.4　补充　树级验算与零动量转移

在远离极点处省略无穷小处方，$`\widehat S^{-1}(p)=m+i\not\!p`$。于是

```math
e[(m+i\not\!p')-(m+i\not\!p)] =ie(p'-p)_\mu C^\mu=k_\mu V_0^\mu .
```

若 $`\widehat{\mathbb{S}}^{-1}=m+i\not\!p-\Sigma`$，写 $`V^\mu=ieC^\mu+\Lambda^\mu`$，则

```math
k_\mu\Lambda^\mu(p+k,p)=-e[\Sigma(p+k)-\Sigma(p)] .
```

在调节后且零动量转移极限光滑时，对 $`k_\nu`$ 求导再令 $`k=0`$，得到

```math
V^\nu(p,p)=e\frac{\partial\widehat{\mathbb{S}}^{-1}(p)}{\partial p_\nu} =ieC^\nu-e\frac{\partial\Sigma(p)}{\partial p_\nu}.
```

原式直接代 $`k=0`$ 只会给出 $`0=0`$。先求导才能读出顶点。对有限 $`k`$，恒等式只固定收缩结果。例如磁矩项含反对称矩阵 $`S^{\mu\nu}=-i[C^\mu,C^\nu]/4`$，有 $`k_\mu S^{\mu\nu}k_\nu=0`$，所以不能从这条式子单独算出上节课的 $`F_2(0)`$。

## 6　康普顿散射与完整四点顶点　手稿第 7—8 页

### 6.1　把外线分组

考虑

```math
e^-(p,s)+\gamma(k,\lambda) \longrightarrow e^-(p',s')+\gamma(k',\lambda'), \qquad p+k=p'+k'.
```

两条电子外线满足 $`p^2=p'^2=-m^2`$，两条光子外线满足 $`k^2=k'^2=0`$。内部电子一般离壳。按檀老师笔记第 117—118 页的规则，用完整传播子连接完整 1PI 顶点，枚举所有树形连接。把每个圆内部展开后，里面可以有任意多圈。

康普顿散射的两种完整电子交换和独立四点核 

![图 109](./images/fig109.png)

**图 4　三个非零结构。** 沿电子箭头从 $`p`$ 读到 $`p'`$。左图先接 $`k`$，中图先接 $`k'`$，右图只有一个四点核。“先、后”表示沿费米线的排列，协变图已经包含时间排序。中间的双实线分别给 $`\widehat{\mathbb{S}}(q_s)`$ 和 $`\widehat{\mathbb{S}}(q_u)`$。两幅交换图中每个圆都只接一条光子线和两条电子线。

为什么只需考虑一个四点块或两个三点块？把二点修正全部吸入完整内线后，设一棵树上有 $`N_0`$ 个顶点，$`N_1=N_0-1`$ 条内边，顶点 $`v`$ 的腿数为 $`n_v\ge3`$。四条外腿给出

```math
\sum_v n_v=2N_1+4,\qquad \sum_v(n_v-2)=2 .
```

正整数拆分只有 $`2`$ 和 $`1+1`$。对后一种情形，四条外腿两两分组有三种分法。

1. $`(p,k)`$ 与 $`(p',k')`$ 分组。中间电子带 $`q_s=p+k=p'+k'`$。

2. $`(p,k')`$ 与 $`(p',k)`$ 分组。中间电子带 $`q_u=p-k'=p'-k`$。

3. $`(k,k')`$ 与 $`(p,p')`$ 分组。两个外光子一侧总电荷为零，不能只伸出一条带电费米线。若接光子，左块就成了三光子顶点。

第三种正是手稿上方和页底重复画的候选图。只要两端仍各连着两个光子、两个电子，改变画法或交换内部线的方向都不能产生新的独立交换道。

![图 110](./images/fig110.png)

**图 5　候选交换与 Furry 定理。** 左侧双波浪线为完整光子传播子。右侧只画三光子顶点最低阶的两个相反圈向。三条光子腿保持原标号，反向后两图贡献相反。

**为什么三光子顶点消失？** 电荷共轭算符记作 $`\mathcal C`$，以区别于 $`C^\mu`$。在电荷共轭对称的 QED 真空中，$`\mathcal C A_\mu\mathcal C^{-1}=-A_\mu`$，真空只可能多出一个相位。于是

```math
\langle\mathrm T A_\mu A_\nu A_\rho\rangle =(-1)^3\langle\mathrm T A_\mu A_\nu A_\rho\rangle=0 .
```

截腿后 $`V_{3\gamma}=0`$。用手稿的圈图语言说，纯光子三点图的各闭合费米圈上，光子端点总数为 $`3+2N_{\gamma,\mathrm{int}}`$，必为奇数。至少有一个圈带奇数个光子插入。反转该圈，奇数个矢量耦合给出负号，配对后相消。“奇”指**某圈上光子插入数为奇数**。这个论证也覆盖更高阶图。

### 6.2　问题三　为什么前面的图没有包含四点顶点？

**看能否切断一条内线，把整张图分成两个各带一条外光子腿的三点部分。** 若能切开，图可归入 $`V^\mu\widehat{\mathbb{S}} V^\nu`$ 或交换光子次序的项。若任意切断一条内线后图仍连通，就属于四点 1PI 核 $`V^{\mu\nu}`$。这里先截去外腿，再做判断。

![图 111](./images/fig111.png)

**图 6　两张同为 **$`e^4`$** 阶的图。** 下方是两个外光子，上方弧线是一条虚光子，红色虚线只标出要剪断的那一小段电子线。

- 左图中，虚光子的两个端点都在切口左侧。剪断后左边是一圈三点顶点，右边是树级三点顶点。这张图已包含在图 4 的第一项。

- 右图中，虚光子跨过两个外光子插入。剪断中间电子线后，左右仍由上方光子相连。剪断上方光子时，下方电子路径仍通。剪断任一圈内电子段也还有绕行路径。它必须放进独立的 $`V^{\mu\nu}`$。

“完整三点顶点”允许内部修正到任意阶，同时保持对外只有三条腿。若把右图也塞进左侧三点顶点，跨过切口的虚光子还要从那里伸出去，多出一个接口。中间的完整电子传播子本身只有两个费米端点，同样不能容纳两条额外的外光子腿。

还要分清**四点**与**四个基本顶点**。前者数截腿后还剩几个外部接口，后者数微扰展开用了几次相互作用。图 6 两边各用了四个基本顶点，只有右图是四点 1PI 图。旋量 QED 的基本相互作用 $`ieA_\mu\bar\Psi C^\mu\Psi`$ 对 $`A`$ 只有一次，故

```math
\begin{aligned} V^\mu&=ieC^\mu+V_{[3]}^\mu+O(e^5),\\ \widehat{\mathbb{S}}&=\widehat S+\widehat S\Sigma_{[2]}\widehat S+O(e^4),\\ V^{\mu\nu}&=V_{[4]}^{\mu\nu}+O(e^6). \end{aligned}
```

下标方括号标记 $`e`$ 的幂次。固定一个光子次序时，四阶项各自的来源为

```math
\begin{aligned} \mathcal M_{s,[4]}^{\mu\nu} ={}&V_{[3]}^\mu\widehat S V_0^\nu +V_0^\mu\widehat S V_{[3]}^\nu\\ &+V_0^\mu\widehat S\Sigma_{[2]}\widehat S V_0^\nu . \end{aligned}
```

另一个次序也有这三项。还须另加一次 $`V_{[4]}^{\mu\nu}`$，其中已经包含外光子互换的 1PI 排列。若只算到 $`e^2`$ 阶，旋量 QED 确实只剩两张树图。

### 6.3　按第 8 页写出完整散射振幅

固定 $`\mu`$ 对应出射光子、$`\nu`$ 对应入射光子。按讲义的极化约定，入射取复共轭，出射不取。记 $`u=u_s(\mathbf p)`$，$`\bar u'=\bar u_{s'}(\mathbf p')`$。把重复出现的外线因子提出，

```math
\begin{aligned} \mathcal T_{\gamma e\to\gamma e} &=\varepsilon_{\lambda'\mu}(\hat{\mathbf k}') \varepsilon_{\lambda\nu}^*(\hat{\mathbf k}) \bar u'\mathcal M^{\mu\nu}u,\\ \mathcal M^{\mu\nu} &=\mathcal M_s^{\mu\nu}+\mathcal M_u^{\mu\nu} +V^{\mu\nu}(p',p;-k',k). \end{aligned}
```

两条电子交换链分别是

```math
\begin{aligned} \mathcal M_s^{\mu\nu} &=V^\mu(p',q_s)\widehat{\mathbb{S}}(q_s)V^\nu(q_s,p),\\ \mathcal M_u^{\mu\nu} &=V^\nu(p',q_u)\widehat{\mathbb{S}}(q_u)V^\mu(q_u,p). \end{aligned}
```

四点核的两个光子动量都按流入计，故为 $`-k',k`$。第二项中矩阵次序互换，外线极化因子保持原来的指标分配。沿电子线从入射端读图时，最先遇到的矩阵写在最靠近右侧 $`u`$ 的地方。两图相加，因为交换的是两个光子。

### 6.4　补充　用今天的恒等式检查为什么需要四点核

把入射极化替换为 $`k_\nu`$。由 $`k=q_s-p=p'-q_u`$，

```math
\begin{aligned} k_\nu V^\nu(q_s,p)&=e[\widehat{\mathbb{S}}^{-1}(q_s)-\widehat{\mathbb{S}}^{-1}(p)],\\ k_\nu V^\nu(p',q_u)&=e[\widehat{\mathbb{S}}^{-1}(p')-\widehat{\mathbb{S}}^{-1}(q_u)] . \end{aligned}
```

按在壳方案，$`\widehat{\mathbb{S}}^{-1}(p)u=0`$，$`\bar u'\widehat{\mathbb{S}}^{-1}(p')=0`$。把逆传播子和邻接传播子相消，

```math
\begin{aligned} k_\nu\bar u'\mathcal M_s^{\mu\nu}u &=e\bar u'V^\mu(p',q_s)u,\\ k_\nu\bar u'\mathcal M_u^{\mu\nu}u &=-e\bar u'V^\mu(q_u,p)u. \end{aligned}
```

树级两处都是 $`ieC^\mu`$，恰好相消。完整顶点依赖两个电子动量，这两个取值一般不同。由四点 Ward 恒等式，按上面的振幅符号约定，四点项恰好补齐

```math
k_\nu\bar u'V^{\mu\nu}u =e\bar u'[V^\mu(q_u,p)-V^\mu(p',q_s)]u .
```

相加得到 $`k_\nu\bar u'\mathcal M^{\mu\nu}u=0`$。所以若只把树图里的电子线和三点顶点换成完整量，漏掉四点项，连这个检验一般也通不过。这个收缩关系只检验纵向部分，不能据此重建整个四点核。

## 7　标量 QED 的拉氏量与费曼规则　手稿第 8—9 页

### 7.1　把旋量换成复标量

考虑 Maxwell 场 $`A_\mu`$ 和带电复标量场 $`\varphi`$。这一节 $`m`$ 代表带电标量的质量，$`\lambda`$ 是标量自耦合。取

```math
D_\mu\varphi=(\partial_\mu-ieA_\mu)\varphi,\qquad (D^\mu\varphi)^*=(\partial^\mu+ieA^\mu)\varphi^* .
```

手稿的拉氏量是

```math
\begin{aligned} \mathcal L={}&-\frac14F_{\mu\nu}F^{\mu\nu} -(D^\mu\varphi)^*D_\mu\varphi\\ &-m^2\varphi^*\varphi-\frac{\lambda}{2!2!}(\varphi^*)^2\varphi^2 . \end{aligned}
```

逐项展开两个括号，尤其注意第二行两个交叉项的相对负号，

```math
\begin{aligned} \mathcal L_0={}&-\frac14F_{\mu\nu}F^{\mu\nu} -(\partial^\mu\varphi^*)(\partial_\mu\varphi)-m^2\varphi^*\varphi,\\ \mathcal L_1={}&+ie A_\mu(\partial^\mu\varphi^*)\varphi -ie A_\mu\varphi^*(\partial^\mu\varphi),\\ \mathcal L_2={}&-e^2 A^\mu A_\mu\varphi^*\varphi,\\ \mathcal L_3={}&-\frac{\lambda}{4}(\varphi^*)^2\varphi^2 . \end{aligned}
```

$`\mathcal L_0`$ 给自由传播子。后三行的编号按手稿的三类顶点排列。$`\mathcal L_2`$ 中的负号来自整体负号乘 $`(+ie)(-ie)=+e^2`$。这里动能里有两个协变导数，所以两个光子可以直接接在同一基本顶点上。与 §6 对照，旋量动能只有一个协变导数。

### 7.2　规则 (i)、(ii)　两种传播子

![图 112](./images/fig112.png)

**图 7　自由传播子。** 左图的两个点是场插入位置，箭头从 $`\varphi^*(y)`$ 指向 $`\varphi(x)`$。右图箭头标出光子的参考动量。若反过来规定同一条内线的动量方向，标出的动量也要变号。

**(i) 复标量内线。** 对 $`\varphi`$ 与 $`\varphi^*`$ 作收缩，

```math
\begin{aligned} \langle\mathrm T\varphi(x)\varphi^*(y)\rangle_0 &=\int[dp]\,e^{ip\cdot(x-y)}\widehat\Delta_{\varphi,0}(p),\\ \widehat\Delta_{\varphi,0}(p)&=\frac{1}{p^2+m^2-i\epsilon}. \end{aligned}
```

相同电荷的两场不能直接收缩，$`\langle\mathrm T\varphi\varphi\rangle_0=\langle\mathrm T\varphi^*\varphi^*\rangle_0=0`$。这就是第 10 页计算对称因子时不能随便翻转标量线的原因。

**(ii) 光子内线。** 加入 $`-(\partial_\mu A^\mu)^2/(2\xi)`$ 后，无质量光子在 $`R_\xi`$ 规范下的传播子为

```math
\widehat\Delta_0^{\mu\nu}(k) =\frac{1}{k^2-i\epsilon} \left[g^{\mu\nu}-(1-\xi)\frac{k^\mu k^\nu}{k^2}\right].
```

取 $`\xi=1`$ 得 Feynman 规范。此时若需要红外调节，按手稿另写为 $`g^{\mu\nu}/(k^2+m_\gamma^2-i\epsilon)`$。选规范与引入红外调节是两个独立步骤，详见 §8。

### 7.3　规则 (iii)—(v)　三类基本顶点

复标量与单光子、双光子及四标量顶点 

![图 113](./images/fig113.png)

**图 8　每个黑点都是一个基本顶点。** 沿标量箭头记入射动量为 $`p`$、出射动量为 $`p'`$，对应手稿第 9 页的 $`k,k'`$。采用讲义的测度，图中给出的顶点因子可直接使用，无需再逐点乘 $`i`$。

**(iii) 一个光子，两条标量腿。** 入射标量带 $`e^{ip\cdot x}`$，出射标量对应 $`e^{-ip'\cdot x}`$。导数分别给 $`ip^\mu`$ 和 $`-ip'^\mu`$。把它们代入 $`\mathcal L_1`$，

```math
\begin{aligned} V_{\varphi,0}^\mu(p',p) &=ie(-ip'^\mu)-ie(ip^\mu)\\ &=\boxed{e(p'+p)^\mu}. \end{aligned}
```

一个很快的检验是令光子流入动量 $`q=p'-p`$。则

```math
\begin{aligned} q_\mu V_{\varphi,0}^\mu&=e(p'^2-p^2)\\ &=e[\widehat\Delta_{\varphi,0}^{-1}(p') -\widehat\Delta_{\varphi,0}^{-1}(p)] . \end{aligned}
```

这正是标量的树级 Ward 恒等式。

**(iv) 两个光子，两条标量腿。** 这叫接触顶点或 seagull 顶点。$`\mathcal L_2=-e^2g^{\rho\sigma}A_\rho A_\sigma\varphi^*\varphi`$ 中的两个光子可按两种顺序接到 $`\mu,\nu`$，

```math
\begin{aligned} -e^2g^{\rho\sigma} (\delta_\rho^\mu\delta_\sigma^\nu+\delta_\rho^\nu\delta_\sigma^\mu) &=\boxed{-2e^2g^{\mu\nu}} . \end{aligned}
```

等价地，先写成 $`(-2e^2g^{\rho\sigma})A_\rho A_\sigma\varphi^*\varphi/2!`$。顶点规则中的 $`2`$ 已计入这两种连接，后面不再重复乘。

**(v) 四条标量腿。** 两个 $`\varphi`$ 和两个 $`\varphi^*`$ 各有 $`2!`$ 种排列，所以

```math
-\frac{\lambda}{2!2!}\times2!\times2!=\boxed{-\lambda}.
```

图 8 右侧两条箭头指入，两条指出。$`1/4`$ 的写法使顶点因子正好等于 $`-\lambda`$。此自耦合与电荷是两个独立参数，四标量相互作用也与局域 $`U(1)`$ 对称性相容。

## 8　问题四　为什么引入光子质量 $`m_\gamma`$？　手稿第 9 页

**有些带电粒子的在壳计算对任意低能的光子都敏感。** 讲义用一个很小的 $`m_\gamma>0`$ 暂时切断这个红外区域。它的作用可从谱和积分两个角度看清楚。第 9 页下方那两张光子自能图本身没有内部光子线，不需要给标量分母加上 $`m_\gamma`$。

### 8.1　从谱看　带电粒子与带电粒子加软光子

用 $`s=-P^2`$ 表示整个中间态的不变质量平方。单个质量 $`m`$ 的粒子在 $`s=m^2`$。对质量为零的光子，在带电粒子静止系里取 $`p=(m,\mathbf0)`$、$`k=(\omega,\mathbf k)`$，则

```math
s=-(p+k)^2=m^2+2m\omega .
```

光子能量可以任意小。含一个带电粒子和一个光子的连续谱因此可以任意逼近单粒子壳。若临时取 $`k^2=-m_\gamma^2`$，则

```math
\begin{aligned} \omega_{\mathbf k}&=\sqrt{\mathbf k^2+m_\gamma^2}\ge m_\gamma,\\ s&=m^2+m_\gamma^2+2m\omega_{\mathbf k} \ge(m+m_\gamma)^2 . \end{aligned}
```

红外调节前后带电单粒子壳与连续谱阈值的位置 

![图 114](./images/fig114.png)

**图 9　横轴是 **$`\sqrt{s}`$**。** 红线只标出单粒子壳的位置，蓝色区域表示连续谱的支撑范围，不代表具体谱密度。左图不预设严格无质量极限存在孤立极点。右图阈值移到 $`m+m_\gamma`$，与 $`m`$ 相隔 $`m_\gamma`$。

这就是合并讲义第 215—216 页讨论 LSZ 时所需的间隔。保留调节量时，可以把极点与支切分开，规定极点位置和留数，再处理软辐射。直接把 $`m_\gamma`$ 置零后，带电态的孤立极点假设需要重新审视。

### 8.2　从积分看　它和 $`i\epsilon`$ 有什么区别？

在 $`\xi=1`$ 的计算中暂用

```math
\widehat\Delta_{0,m_\gamma}^{\mu\nu}(\ell) =\frac{g^{\mu\nu}}{\ell^2+m_\gamma^2-i\epsilon}, \qquad m_\gamma\to0^+ .
```

以在壳顶点修正为例。若 $`\ell`$ 很软，两个相邻带电传播子的分母满足

```math
(p+\ell)^2+m^2=2p\cdot\ell+\ell^2,\qquad (p'+\ell)^2+m^2=2p'\cdot\ell+\ell^2 .
```

将软动量各分量同时缩小，记尺度为 $`r`$。一般方向上光子分母是 $`r^2`$ 阶，两条带电分母各是 $`r`$ 阶，四维径向测度为 $`r^3dr`$。在分子不额外压低软区时，幂次计数给出

```math
\frac{r^3dr}{r^2\,r\,r}=\frac{dr}{r}.
```

以下只演示对数的来源。以 $`\Lambda_{\mathrm{soft}}`$ 表示软区上界，用一个径向模型模拟调节后的积分，

```math
\begin{aligned} \int_0^{\Lambda_{\mathrm{soft}}}\frac{r\,dr}{r^2+m_\gamma^2} &=\frac12\ln\frac{\Lambda_{\mathrm{soft}}^2+m_\gamma^2}{m_\gamma^2}\\ &\simeq\ln\frac{\Lambda_{\mathrm{soft}}}{m_\gamma} \quad (m_\gamma\ll\Lambda_{\mathrm{soft}}) . \end{aligned}
```

这也解释了前一讲顶点计算里 $`\ln(m/m_\gamma)`$ 的来源。真实积分的系数还要由分子与角积分决定。

- $`-i\epsilon`$ 指定如何绕过极点，给出时间序传播子的边界条件。它不会给实光子能量设定正的下限。

- $`m_\gamma`$ 暂时改变软区色散和谱阈值。高动量时 $`m_\gamma^2`$ 可忽略，因此它也消不掉紫外发散。

- $`\xi=1`$ 简化了传播子的张量结构，不能自动调节红外发散。直接向原拉氏量加入普通光子质量项会破坏原有局域规范不变性。这里按讲义作临时红外调节，涉及规范恒等式时需保持调节方案一致，可用规范不变的 Stueckelberg 实现。

### 8.3　什么时候才能让 $`m_\gamma`$ 趋于零？

设探测器分辨能量为 $`E_0`$，取 $`m_\gamma\ll E_0`$。实验上把未分辨的软光子也计入同一结果。例如测量康普顿散射，在树级截面之上的第一阶修正中，要合并虚修正与多发射一颗不可分辨光子的概率，

```math
\begin{aligned} d\sigma_{\mathrm{incl}}(E_0) =d\sigma_{\mathrm{Born}}+\lim_{m_\gamma\to0^+}\Big[ &d\sigma_{\mathrm{virt}}(m_\gamma)\\ &+d\sigma_{\mathrm{real}}(\omega<E_0;m_\gamma)\Big] \end{aligned}
```

上式写到这一阶为止。对红外安全的测量，虚、实两项中依赖 $`\ln m_\gamma`$ 的部分抵消，可以留下对真实探测阈值 $`E_0`$ 的依赖。更高阶要按同一测量条件对多个不可分辨光子的末态求和。单独已经红外有限的量可直接取极限。

## 9　标量 QED 的一圈光子自能　手稿第 9—10 页

### 9.1　从两张图写出积分

![图 115](./images/fig115.png)

**图 10　两种不同的连接都从 **$`e^2`$** 开始。** 左边斜纹圆是截去两条外光子传播子的光子自能。中间为两条有向标量线构成的泡图，右边为一条标量线在同一个双光子顶点闭合的接触图。两张图都只有一个独立圈动量。图中的 $`O(e^4)`$ 沿用手稿的电磁阶数计法，独立自耦合的计数见下文。

取外光子动量 $`k`$ 从左向右，标量圈下半段沿箭头为 $`\ell`$，上半段为 $`\ell+k`$。简记

```math
D_\ell=\ell^2+m^2-i\epsilon,\qquad D_{\ell+k}=(\ell+k)^2+m^2-i\epsilon .
```

左边顶点给 $`e[\ell^\mu+(\ell+k)^\mu]`$，右边给 $`e[(\ell+k)^\nu+\ell^\nu]`$。标量圈无闭合费米圈的负号。两项分别为

```math
\begin{aligned} \Pi_{\mathrm{bub}}^{\mu\nu}(k) &=\frac{+1}{1}\int[d\ell]\, \frac{e(2\ell+k)^\mu\,e(2\ell+k)^\nu}{D_{\ell+k}D_\ell},\\ \Pi_{\mathrm{sg}}^{\mu\nu}(k) &=\frac{+1}{1}\int[d\ell]\,\frac{-2e^2g^{\mu\nu}}{D_\ell}. \end{aligned}
```

相加即为手稿最后一页的式子，

```math
\boxed{ \begin{aligned} \Pi^{\mu\nu}_{\mathrm{1\,loop}}(k) =e^2\int\frac{-i\,d^4\ell}{(2\pi)^4} \left[ \frac{(2\ell+k)^\mu(2\ell+k)^\nu}{D_{\ell+k}D_\ell} -\frac{2g^{\mu\nu}}{D_\ell} \right]. \end{aligned}}
```

若只列纯电磁修正，$`\Pi^{\mu\nu}=\Pi_{\mathrm{1\,loop}}^{\mu\nu}+O(e^4)`$。若 $`\lambda`$ 独立计阶，两圈起还可有 $`e^2\lambda`$ 等混合阶。常用 $`\lambda=O(e^2)`$ 的计法也能把这些项合入 $`O(e^4)`$。

### 9.2　为什么两个对称因子都是 1？

固定外端的 $`(k,\mu)`$ 和 $`(k,\nu)`$。泡图中有两个三点顶点，展开指数产生 $`1/2!`$，两个已标号的外光子分配到两顶点有 $`2!`$ 种。剩下的跨点收缩只有 $`\varphi(x)`$ 接 $`\varphi^*(y)`$，$`\varphi(y)`$ 接 $`\varphi^*(x)`$。把上、下两条线直接对换会把箭头一起反过来，无法保持每个端点的场类型。于是 $`2!/2!=1`$。

接触图只有一个顶点。两个外光子的 $`2!`$ 已吸收在 $`-2e^2g^{\mu\nu}`$ 中，剩下的一个 $`\varphi`$ 和一个 $`\varphi^*`$ 只有一种配对。自环翻转会交换这两个不同的场，因此同样没有额外的 $`1/2`$。

按此前的记号，$`N_0`$ 为顶点数、$`N_1`$ 为内部边数、$`N_2`$ 为独立圈数、$`N_3`$ 为连通块数。两图依次有

```math
\begin{aligned} \text{泡图}\quad &(N_0,N_1,N_2,N_3)=(2,2,1,1),\\ \text{接触图}\quad &(N_0,N_1,N_2,N_3)=(1,1,1,1). \end{aligned}
```

均满足 $`N_2=N_1-N_0+N_3=1`$。右图虽然只出现一个标量分母，仍有一份完整的四维积分。

### 9.3　补充验算　少了接触图会怎样？

单独两项有紫外发散。以下在允许平移圈动量的正则化下计算，例如维数正规化。先观察

```math
k_\mu(2\ell+k)^\mu=2\ell\cdot k+k^2 =D_{\ell+k}-D_\ell .
```

用它消去一个分母，

```math
\begin{aligned} k_\mu\Pi_{\mathrm{bub}}^{\mu\nu} &=e^2\int[d\ell]\,(2\ell+k)^\nu \left(\frac1{D_\ell}-\frac1{D_{\ell+k}}\right)\\ &=e^2\int[d\ell]\,\frac{(2\ell+k)^\nu}{D_\ell} -e^2\int[dr]\,\frac{(2r-k)^\nu}{D_r}. \end{aligned}
```

第二项令 $`r=\ell+k`$，所以分子 $`2\ell+k=2r-k`$。把哑变量重新记为 $`\ell`$，

```math
\begin{aligned} k_\mu\Pi_{\mathrm{bub}}^{\mu\nu} &=e^2\int[d\ell]\, \frac{(2\ell+k)^\nu-(2\ell-k)^\nu}{D_\ell}\\ &=2e^2 k^\nu\int[d\ell]\,\frac1{D_\ell},\\ k_\mu\Pi_{\mathrm{sg}}^{\mu\nu} &=-2e^2 k^\nu\int[d\ell]\,\frac1{D_\ell}. \end{aligned}
```

因此

```math
\boxed{k_\mu(\Pi_{\mathrm{bub}}^{\mu\nu}+\Pi_{\mathrm{sg}}^{\mu\nu})=0 .}
```

这也逐项检验了手稿中的负号、系数 $`2`$ 和两个对称因子。接触图没有外动量流过标量圈，但它恰好消掉泡图收缩后留下的局域项。若直接平移带硬截断的发散积分，积分区域的边界也会改变，不能略过这个条件。

### 9.4　回看第 7 页和第 9 页的“四点”

| 比较项 | 旋量 QED 的康普顿四点核 | 标量 QED 的双光子基本顶点 |
| --- | --- | --- |
| 对外的四条腿 | 两条电子腿、两条光子腿 | 两条标量腿、两条光子腿 |
| 来源 | 两个三点块经一条内线连接所覆盖不到的 1PI 图 | 动能展开中的 $`-e^2A^2\varphi^*\varphi`$ |
| 最低非零阶 | 一圈，$`e^4`$ | 树级，$`e^2`$ |
| 漏掉的后果 | 完整康普顿振幅缺少不可约部分 | 一圈光子自能无法消去纵向项 |

读图时先数对外的腿，再试着切断一条内部传播线，最后才数基本耦合的幂次。这样可以分别回答“这是几点函数”“它是否已计入交换图”和“它从哪一阶开始”。
