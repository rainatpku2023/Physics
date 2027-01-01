# 12月9日笔记：旋量 QED 的微扰计算与 Feynman 规则

依据本次 17 页手写笔记，按原稿的推导次序整理为中文；参照檀时钠老师讲义 PDF 第 97—105 页的 “Spinor Quantum Electrodynamics: Perturbative Approach” 核对。正文保留单粒子态、LSZ、路径积分展开、两种 Wick 收缩、截肢计算和动量空间规则；额外解释以“补充”标出，记号校正另作说明。所有图均重新绘制，箭头放在线段中部。

## 0. 约定与记号

沿用课堂的度规与 Clifford 矩阵：

```math
g_{\mu\nu}=\operatorname{diag}(-1,+1,+1,+1), \qquad \{C^\mu,C^\nu\}=2g^{\mu\nu}\mathbf 1.
```

```math
p\cdot x=-p^0x^0+\mathbf p\cdot\mathbf x, \qquad p^2=-(p^0)^2+\mathbf p^2, \qquad \partial^2=\partial_\mu\partial^\mu.
```

```math
\not\!p=C^\mu p_\mu, \qquad \not\!\partial=C^\mu\partial_\mu, \qquad \bar\Psi=\Psi^\dagger iC^0.
```

这里的 $`C^\mu`$ 是老师使用的四个 Clifford 矩阵，不是另一本教材中可能记作 $`C`$ 的电荷共轭矩阵。采用课堂的实矩阵表示，$`C^{\mu *}=C^\mu`$，并有 $`(C^0)^\dagger=-C^0`$，所以 $`(iC^0)^\dagger=iC^0`$。

正能量在壳动量和积分测度为

```math
p^0=\omega_{\mathbf p}=\sqrt{\mathbf p^2+m^2}>0, \qquad p^2=-m^2, \qquad \widetilde{dp}=\frac{d^3\mathbf p}{(2\pi)^3\,2\omega_{\mathbf p}}.
```

本文区分三个容易混淆的符号：

- $`S(x-y)`$：自由费米传播子，是旋量指标上的矩阵。

- $`S_0,S_1`$：自由作用量与相互作用作用量；总作用量写为 $`S_{\mathrm{act}}=S_0+S_1`$。

- $`\mathcal T_{fi}`$：去掉整体动量守恒因子后的散射因子；$`\mathrm T`$ 则表示含费米符号的时间排序。

光子传播子用 $`\Delta_{\mu\nu}`$。分母统一使用 $`i\epsilon`$，其中 $`\epsilon>0`$，最后按 Feynman 处方取极限。

场的 Fourier 变换统一定义为

```math
\widetilde\Psi(k)=\int d^4x\,e^{-ik\cdot x}\Psi(x), \qquad \widetilde{\bar\Psi}(k)=\int d^4x\,e^{-ik\cdot x}\bar\Psi(x).
```

## 1. 旋量 QED 的拉格朗日量

【对应原稿第 1 页】

旋量 QED 描述带电 Dirac 场与电磁场的相互作用：

```math
\mathcal L =-\bar\Psi\left[C^\mu(\partial_\mu-ieA_\mu)+m\right]\Psi -\frac14F_{\mu\nu}F^{\mu\nu},
```

其中

```math
F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu.
```

展开协变导数，得到

```math
\mathcal L =\underbrace{-\bar\Psi(\not\!\partial+m)\Psi}_{\mathcal L_{\mathrm{Dirac}}} \underbrace{-\frac14F_{\mu\nu}F^{\mu\nu}}_{\mathcal L_{\mathrm{EM}}} +\underbrace{A_\mu\bar\Psi\,ieC^\mu\Psi}_{\mathcal L_{\mathrm{int}}}.
```

因此，一个相互作用顶点连接一条光子线和两段费米线。$`e`$ 是耦合常数；微扰计算就是按 $`e`$ 的幂次展开。

**补充：顶点中的两个 **$`i`$** 要分清。** 相互作用密度已经含有 $`ieC^\mu`$；路径积分权重 $`e^{iS_{\mathrm{act}}}`$ 展开后，每个顶点还带一个来自 $`iS_1`$ 的 $`i`$。按老师的规则，把前者留在顶点因子 $`ieC^\mu`$ 中，后者放在位置空间测度 $`i\,d^4y`$ 中。

## 2. 自由 Dirac 场与单粒子态

【对应原稿第 1—2 页】

### 2.1 模展开及两类粒子

先取 $`e=0`$。场算符展开为

```math
\widehat\Psi(x) =\sum_s\int\widetilde{dp}\, \left[ b_s(\mathbf p)u_s(\mathbf p)e^{ip\cdot x} +d_s^\dagger(\mathbf p)v_s(\mathbf p)e^{-ip\cdot x} \right], \qquad v_s(\mathbf p)\equiv u_s^*(\mathbf p).
```

其中 $`s`$ 标记两个自旋态。$`b_s`$ 湮灭 $`b`$ 型粒子，$`d_s^\dagger`$ 产生 $`d`$ 型反粒子。这里的 $`v=u^*`$ 使用了课堂的实 $`C^\mu`$ 表示。

定义

```math
|p,s,+\rangle=b_s^\dagger(\mathbf p)|0\rangle, \qquad |p,s,-\rangle=d_s^\dagger(\mathbf p)|0\rangle.
```

去掉真空常数后的守恒荷为

```math
\begin{aligned} Q &=\int d^3\mathbf x\,\Psi^\dagger\Psi-\text{真空常数}\\ &=\sum_s\int\widetilde{dp}\, \left[b_s^\dagger(\mathbf p)b_s(\mathbf p) -d_s^\dagger(\mathbf p)d_s(\mathbf p)\right]. \end{aligned}
```

于是

```math
Q|p,s,\pm\rangle=\pm|p,s,\pm\rangle.
```

$`Q`$ 是以耦合参数 $`e`$ 为单位的荷，物理电荷为 $`eQ`$。“$`+`$ 型”指 $`Q`$ 的本征值，不预先规定 $`e`$ 的数值符号；不能仅凭这个标签把电子的物理电荷判断为正。

### 2.2 场作用于真空的矩阵元

由模展开可得

```math
\langle p,s,-|\Psi(x)|0\rangle =v_s(\mathbf p)e^{-ip\cdot x},
```

```math
\langle p,s,+|\bar\Psi(x)|0\rangle =\bar u_s(\mathbf p)e^{-ip\cdot x}, \qquad \bar u_s=u_s^\dagger iC^0.
```

另一方面，荷选择定则给出

```math
\langle0|\Psi(x)|0\rangle=0, \qquad \langle p,s,+|\Psi(x)|0\rangle=0, \qquad \langle p,s,-|\bar\Psi(x)|0\rangle=0.
```

定义

```math
\bar v_s(\mathbf p)=v_s^\dagger(\mathbf p)iC^0.
```

旋量的归一化为

```math
\bar u_s(\mathbf p)u_{s'}(\mathbf p)=2m\delta_{ss'}, \qquad \bar v_s(\mathbf p)v_{s'}(\mathbf p)=-2m\delta_{ss'}.
```

将矩阵元与相应旋量收缩，得到原稿使用的标量投影：

```math
\langle p,s,-|\bar v_s(\mathbf p)\Psi(x)|0\rangle =-2m\,e^{-ip\cdot x},
```

```math
\langle p,s,+|\bar\Psi(x)u_s(\mathbf p)|0\rangle =+2m\,e^{-ip\cdot x}.
```

这里 $`s`$ 固定，不作求和。正、负的 $`2m`$ 来自 $`\bar u u`$、$`\bar v v`$ 的不同归一化。

### 2.3 加入相互作用后的单粒子投影

当 $`e\ne0`$ 时，荷仍然守恒：

```math
[Q,H]=0, \qquad [Q,\Psi(x)]=-\Psi(x), \qquad [Q,\bar\Psi(x)]=+\bar\Psi(x).
```

单粒子态采用相对论归一化：

```math
\langle p,s,\sigma|p',s',\sigma'\rangle =(2\pi)^3\,2\omega_{\mathbf p} \delta^{(3)}(\mathbf p-\mathbf p') \delta_{ss'}\delta_{\sigma\sigma'}, \qquad \sigma,\sigma'\in\{+,-\}.
```

依照课堂的 LSZ 归一化，可把单粒子极点留数吸收到场的归一化中，使上述非零单粒子矩阵元仍取同样形式。如果采用未作这一归一化的场，则应保留相应的 $`Z_\Psi^{1/2}`$ 和 LSZ 外腿因子。

在正能量质量壳附近，固定参考旋量的动量 $`p`$，并令 $`k`$ 接近 $`p`$，有

```math
\bar v_s(\mathbf p)\widetilde\Psi(-k)|0\rangle \simeq 2\pi(-2m)\delta(k^2+m^2)\theta(k^0)|k,s,-\rangle,
```

```math
\widetilde{\bar\Psi}(-k)u_s(\mathbf p)|0\rangle \simeq 2\pi(2m)\delta(k^2+m^2)\theta(k^0)|k,s,+\rangle.
```

这里只写出相关的单粒子质量壳部分。“$`\simeq`$”还包含参考旋量 $`u_s(\mathbf p),v_s(\mathbf p)`$ 在 $`k\to p`$ 时的投影，不是整个场作用于真空的完整谱分解。

**记号校正。** 原稿第一条写作 $`\widetilde\Psi(k)`$，第二条写作 $`\widetilde{\bar\Psi}(-k)`$。使用第 0 节统一的 Fourier 定义，两条都应取 $`-k`$，与老师讲义一致。原因是产生单粒子的项含 $`e^{-ipx}`$：

```math
\int d^4x\,e^{ikx}e^{-ipx} =(2\pi)^4\delta^{(4)}(k-p),
```

```math
\int\widetilde{dp}\,(2\pi)^4\delta^{(4)}(k-p) =\frac{2\pi}{2\omega_{\mathbf k}}\delta(k^0-\omega_{\mathbf k}) =2\pi\delta(k^2+m^2)\theta(k^0).
```

**补充：适用范围。** 本节按课程的微扰单粒子及 LSZ 框架讨论。严格的无质量光子 QED 存在软光子与带电渐近态问题；这里的树级计算不展开这一红外问题。

## 3. 例子：两个相同 $`b`$ 型粒子的散射与 LSZ 公式

【对应原稿第 3 页】

考虑过程

```math
b+b\longrightarrow b+b,
```

```math
(p_1,s_1,+)+(p_2,s_2,+) \longrightarrow (p'_1,s'_1,+)+(p'_2,s'_2,+).
```

固定入射、出射粒子的排列次序，记

```math
|i\rangle=|p_1s_1+;p_2s_2+\rangle, \qquad |f\rangle=|p'_1s'_1+;p'_2s'_2+\rangle.
```

定义连通散射振幅

```math
\langle f,\mathrm{out}|i,\mathrm{in}\rangle_{\mathrm{conn}} =i(2\pi)^4\delta^{(4)}(p_1+p_2-p'_1-p'_2)\,\mathcal T_{fi}.
```

为简化旋量的书写，定义

```math
u_i=u_{s_i}(\mathbf p_i), \qquad \bar u'_j=\bar u_{s'_j}(\mathbf p'_j).
```

利用第 2 节的标量投影，LSZ 可以写为

```math
\begin{aligned} &i(2\pi)^4\delta^{(4)}(p_1+p_2-p'_1-p'_2)\mathcal T_{fi}\\ ={}&\frac1{(2m)^4} \int i\,d^4x_1\,i\,d^4x_2\,i\,d^4x'_1\,i\,d^4x'_2\, e^{ip_1x_1+ip_2x_2-ip'_1x'_1-ip'_2x'_2}\\ &\quad\times(m^2-\partial_{x_1}^2)(m^2-\partial_{x_2}^2) (m^2-\partial_{x'_1}^2)(m^2-\partial_{x'_2}^2)\\ &\quad\times\langle0|\mathrm T \left[(\bar\Psi(x'_2)u'_2)^\dagger (\bar\Psi(x'_1)u'_1)^\dagger \bar\Psi(x_1)u_1\bar\Psi(x_2)u_2\right]|0\rangle_{\mathrm{conn}}. \end{aligned}
```

这里沿用老师的每条外腿 $`i\,d^4x`$ 测度；四条外腿的 $`i^4=1`$。自由 Dirac 方程也蕴含 Klein–Gordon 方程，因为

```math
(m-\not\!\partial)(m+\not\!\partial) =m^2-\partial^2.
```

为了把 LSZ 中的共轭表达式变成标准四点函数，先算

```math
\begin{aligned} (\bar\Psi u)^\dagger &=(\Psi^\dagger iC^0u)^\dagger\\ &=u^\dagger(iC^0)^\dagger\Psi\\ &=u^\dagger iC^0\Psi=\bar u\Psi. \end{aligned}
```

因此需要计算的四点函数是

```math
G_{a'_2a'_1;a_1a_2} =\langle0|\mathrm T \Psi_{a'_2}(x'_2)\Psi_{a'_1}(x'_1) \bar\Psi_{a_1}(x_1)\bar\Psi_{a_2}(x_2)|0\rangle.
```

完整外部旋量因子为

```math
(\bar u'_2)_{a'_2}(\bar u'_1)_{a'_1} (u_1)_{a_1}(u_2)_{a_2}\, G_{a'_2a'_1;a_1a_2}.
```

外部 $`u,\bar u`$ 是普通复数旋量，不是 Grassmann 场，可以抽到期望值之外；四个场的排列顺序则必须保留，它决定后面的相对负号。

## 4. 自由传播子

【对应原稿第 4—5 页】

### 4.1 费米传播子

定义

```math
S_{ab}(x-y) =\langle0|\mathrm T\Psi_a(x)\bar\Psi_b(y)|0\rangle_0.
```

下标 $`0`$ 表示自由理论。平移不变性保证它仅依赖 $`x-y`$。它也可以写成 Grassmann Gaussian 路径积分：

```math
S_{ab}(x) =\frac{\displaystyle\int D\bar\Psi D\Psi\, \Psi_a(x)\bar\Psi_b(0) \exp\left[-i\int d^4z\,\bar\Psi(\not\!\partial+m)\Psi\right]} {\displaystyle\int D\bar\Psi D\Psi\, \exp\left[-i\int d^4z\,\bar\Psi(\not\!\partial+m)\Psi\right]}.
```

Grassmann Gaussian 积分的逆核关系给出

```math
-i(\not\!\partial+m)S(x)=-\mathbf1\delta^{(4)}(x), \qquad (\not\!\partial+m)S(x)=-i\mathbf1\delta^{(4)}(x).
```

采用老师的 Fourier 核约定：

```math
S(x)=\int\frac{-i\,d^4k}{(2\pi)^4}\,\widehat S(k)e^{ikx}, \qquad \boxed{\widehat S(k)=\frac{m\mathbf1-i\not\!k}{k^2+m^2-i\epsilon}}.
```

**补充：分子为什么是 **$`m-i\not\!k`$**？** 由 Clifford 代数，

```math
(\not\!k)^2 =\frac12\{C^\mu,C^\nu\}k_\mu k_\nu =k^2\mathbf1.
```

于是

```math
(m+i\not\!k)(m-i\not\!k) =(m^2+k^2)\mathbf1.
```

所以在 Fourier 空间中，$`(m+i\not\!k)`$ 的逆核正是上述分子除以 $`k^2+m^2`$；$`-i\epsilon`$ 指定时间排序的边界条件。

注意：这里 $`\widehat S`$ 是把公共 $`-i`$ 放到积分测度后剩余的核。若使用普通测度 $`d^4k/(2\pi)^4`$，完整 Fourier 传播子是 $`-i\widehat S(k)`$。后面不能再把这两个约定混用。

### 4.2 光子传播子与规范参数

采用 $`R_\xi`$ 协变规范。加入规范固定项后，自由光子作用量可写为

```math
S_{\mathrm{EM},\xi} =\int d^4x\left[-\frac14F_{\mu\nu}F^{\mu\nu} -\frac1{2\xi}(\partial_\mu A^\mu)^2\right].
```

光子传播子为

```math
\begin{aligned} \Delta^{\mu\nu}(x-y) &=\langle0|\mathrm T A^\mu(x)A^\nu(y)|0\rangle_0\\ &=\int\frac{-i\,d^4k}{(2\pi)^4}\, \widehat\Delta^{\mu\nu}(k)e^{ik(x-y)}, \end{aligned}
```

```math
\boxed{ \widehat\Delta^{\mu\nu}(k) =\frac1{k^2-i\epsilon} \left[g^{\mu\nu}-(1-\xi)\frac{k^\mu k^\nu}{k^2}\right]. }
```

$`\xi`$ 是规范参数；$`\xi=1`$ 为 Feynman 规范，$`\xi\to0`$ 为 Landau 规范。这里保留讲义对纵向项的简写；若单独处理其 $`k^2=0`$ 奇点，应由同一规范固定 Gaussian 积分规定一致的极点处方。

### 4.3 位置空间的图形约定

位置空间的费米传播子、光子传播子与三点顶点 

![图 77](./images/fig077.png)

图 1：实线箭头由 $`\bar\Psi_b(y)`$ 端指向 $`\Psi_a(x)`$ 端，对应 $`S_{ab}(x-y)`$；波浪线对应 $`\Delta_{\mu\nu}(x-y)`$。顶点的箭头一入一出，矩阵指标依次为 $`ieC^\mu_{bc}`$，顶点位置还要积分 $`\int i\,d^4y`$。图中的 $`b,c`$ 是旋量分量指标，与粒子类型 $`b`$ 的字母用法不同。

## 5. 四点函数的路径积分展开与真空泡抵消

【对应原稿第 5—7 页】

### 5.1 把相互作用作用量展开

带规范固定的自由作用量记为 $`S_0`$，相互作用作用量为

```math
S_1=\int d^4y\,A_\mu(y)\bar\Psi_b(y)ieC^\mu_{bc}\Psi_c(y).
```

四点函数的路径积分表达式是

```math
G_{a'_2a'_1;a_1a_2} =\frac{\displaystyle\int D\bar\Psi D\Psi DA\, \Psi_{a'_2}(x'_2)\Psi_{a'_1}(x'_1) \bar\Psi_{a_1}(x_1)\bar\Psi_{a_2}(x_2)e^{iS_0+iS_1}} {\displaystyle\int D\bar\Psi D\Psi DA\,e^{iS_0+iS_1}}.
```

把分子、分母都除以自由真空泛函，得到

```math
G_{a'_2a'_1;a_1a_2} =\frac{\left\langle\mathrm T\Psi_{a'_2}(x'_2)\Psi_{a'_1}(x'_1) \bar\Psi_{a_1}(x_1)\bar\Psi_{a_2}(x_2)e^{iS_1}\right\rangle_0} {\langle\mathrm T e^{iS_1}\rangle_0}.
```

分母按耦合阶数展开为

```math
\langle\mathrm T e^{iS_1}\rangle_0 =1+\langle iS_1\rangle_0 +\frac1{2!}\langle\mathrm T(iS_1)^2\rangle_0 +\frac1{3!}\langle\mathrm T(iS_1)^3\rangle_0+\cdots.
```

没有外部场插入，所以它生成真空图。最低非零修正包含两个顶点、一条闭合费米圈和一条光子线：

真空泛函中的最低阶真空泡 

![图 78](./images/fig078.png)

图 2：这是没有外腿的真空泡示意图；具体权重须由顶点、传播子、费米圈负号和 Wick 计数共同给出。分子中任何与外部四个场完全不相连的真空泡，都由分母抵消。

### 5.2 展开时把场乘积写出来

为避免用一个抽象插入算符掩盖内容，前几阶明确写为

```math
\begin{aligned} G_{a'_2a'_1;a_1a_2} ={}&\left\langle\mathrm T \Psi_{a'_2}(x'_2)\Psi_{a'_1}(x'_1) \bar\Psi_{a_1}(x_1)\bar\Psi_{a_2}(x_2)\right\rangle_0\\ &+\int i\,d^4y\,(ieC^\mu_{bc}) \left\langle\mathrm T \Psi_{a'_2}(x'_2)\Psi_{a'_1}(x'_1) \bar\Psi_{a_1}(x_1)\bar\Psi_{a_2}(x_2) A_\mu(y)\bar\Psi_b(y)\Psi_c(y)\right\rangle_0\\ &+\frac1{2!}\int i\,d^4y_1\,i\,d^4y_2\, (ieC^{\mu_1}_{b_1c_1})(ieC^{\mu_2}_{b_2c_2})\\ &\quad\times\left\langle\mathrm T \Psi_{a'_2}(x'_2)\Psi_{a'_1}(x'_1) \bar\Psi_{a_1}(x_1)\bar\Psi_{a_2}(x_2) A_{\mu_1}(y_1)\bar\Psi_{b_1}(y_1)\Psi_{c_1}(y_1) A_{\mu_2}(y_2)\bar\Psi_{b_2}(y_2)\Psi_{c_2}(y_2) \right\rangle_0+\cdots. \end{aligned}
```

这条等式按图展开理解：右边所有带有独立真空泡的收缩已经删去。三阶项有 $`1/3!`$ 和三个顶点插入；四阶项有 $`1/4!`$ 和四个顶点插入，以此类推。

一阶项中的唯一光子场不能与任何其他光子场收缩，因而为零。同理，没有外部光子的这一个四点函数，其所有奇数阶项都含奇数个自由光子场，Gaussian 平均为零。

### 5.3 去掉真空泡不等于只留下连通四点函数

真空归一化后的四点函数仍有不连通部分：

```math
\begin{aligned} G_{a'_2a'_1;a_1a_2} ={}&\langle\mathrm T\Psi_{a'_2}(x'_2)\bar\Psi_{a_2}(x_2)\rangle \langle\mathrm T\Psi_{a'_1}(x'_1)\bar\Psi_{a_1}(x_1)\rangle\\ &-\langle\mathrm T\Psi_{a'_2}(x'_2)\bar\Psi_{a_1}(x_1)\rangle \langle\mathrm T\Psi_{a'_1}(x'_1)\bar\Psi_{a_2}(x_2)\rangle +G_{\mathrm{conn}}. \end{aligned}
```

这条精确分解中的两点函数是相互作用理论的完整两点函数，并非都等于第 4 节的自由 $`S`$。前两项描述两条彼此独立的粒子传播，以及相同费米子的交换；它们不产生一般的动量转移散射。

对于原稿考虑的 $`p_i\ne p'_j`$ 的一般散射运动学，LSZ 中只有连通部分贡献。因此接下来计算 $`G_{\mathrm{conn}}`$ 的最低非零阶 $`e^2`$，再下一阶为 $`e^4`$。

## 6. 二阶连通项：Wick 收缩、阶乘与费米负号

【对应原稿第 7—10 页】

### 6.1 二阶项的完整出发式

最低阶连通四点函数为

```math
\begin{aligned} G_{\mathrm{conn}}^{(2)} ={}&\frac1{2!}\int i\,d^4y_1\,i\,d^4y_2\, (ieC^{\mu_1}_{b_1c_1})(ieC^{\mu_2}_{b_2c_2})\\ &\times\Big\langle\mathrm T \Psi_{a'_2}(x'_2)\Psi_{a'_1}(x'_1) \bar\Psi_{a_1}(x_1)\bar\Psi_{a_2}(x_2)\\ &\hspace{2em}\times A_{\mu_1}(y_1)\bar\Psi_{b_1}(y_1)\Psi_{c_1}(y_1) A_{\mu_2}(y_2)\bar\Psi_{b_2}(y_2)\Psi_{c_2}(y_2) \Big\rangle_{0,\mathrm{conn}}. \end{aligned}
```

两个光子场必须相互收缩，产生

```math
\langle\mathrm T A_{\mu_1}(y_1)A_{\mu_2}(y_2)\rangle_0 =\Delta_{\mu_1\mu_2}(y_1-y_2).
```

要使四条外腿全部处在同一个连通块中，两个顶点各连接两条外部费米线，再由这一条光子线连接。剩下的问题是：外腿怎样分配到顶点，以及每一种配对的符号是什么。

### 6.2 Grassmann 换序规则

路径积分中的 $`\Psi`$ 和 $`\bar\Psi`$ 都是 Grassmann 奇变量。交换任意两个奇变量给出一个负号，包括交换 $`\Psi`$ 与 $`\bar\Psi`$：

```math
\Psi_a\Psi_b=-\Psi_b\Psi_a, \qquad \bar\Psi_a\bar\Psi_b=-\bar\Psi_b\bar\Psi_a, \qquad \Psi_a\bar\Psi_b=-\bar\Psi_b\Psi_a.
```

但是，一个奇变量跨过两个奇变量时，得到两个负号：

```math
\Psi_c(\Psi_a\bar\Psi_b) =-\Psi_a\Psi_c\bar\Psi_b =+\Psi_a\bar\Psi_b\Psi_c.
```

因此偶数个费米场组成的块，可以作为 Grassmann 偶对象与另一个偶对象交换。Wick 收缩后每个指定分量的 $`S_{ab}`$ 是普通数；但把它们组织成矩阵链时，仍需按指标收缩次序相乘。

**补充：算符语言与路径积分语言。** 上面是路径积分的 Grassmann 换序；在算符语言中，含费米符号的时间排序和 Wick 定理产生相同的置换符号，不能据此说任意时空点的场算符普通乘积都只有一个纯负号而没有反对易子贡献。

我们将每一对费米收缩统一写成 $`\Psi\bar\Psi`$ 的次序。因此

```math
\langle\mathrm T\bar\Psi_b(y)\Psi_a(x)\rangle_0 =-S_{ab}(x-y).
```

### 6.3 为什么 $`1/2!`$ 被抵消

对同一种外腿连接方式，两个相互作用顶点可以分别标为 $`y_1,y_2`$，也可以交换这两个标号。两项只差积分哑变量及对应指标的重命名：

```math
(y_1,\mu_1,b_1,c_1)\longleftrightarrow (y_2,\mu_2,b_2,c_2).
```

两个顶点都是 Grassmann 偶对象，交换整个顶点不引入额外负号。它们给出相同积分，所以每一种连接方式的系数为

```math
\frac{2}{2!}=1.
```

**这一因子 2 来自相同图的两种顶点标号，不是把直接图与交换图相加得到的。** 直接图和交换图具有不同的外腿连接方式，需要分别保留。

### 6.4 直接项的符号：把置换写出来

去掉不产生费米符号的光子场后，原始八个费米场的顺序为

```math
\underbrace{\Psi_{a'_2}}_{1}\, \underbrace{\Psi_{a'_1}}_{2}\, \underbrace{\bar\Psi_{a_1}}_{3}\, \underbrace{\bar\Psi_{a_2}}_{4}\, \underbrace{\bar\Psi_{b_1}}_{5}\, \underbrace{\Psi_{c_1}}_{6}\, \underbrace{\bar\Psi_{b_2}}_{7}\, \underbrace{\Psi_{c_2}}_{8}.
```

这里各场的位置仍依照第 6.1 节，编号仅用于追踪置换。

直接连接取

```math
x_2\longrightarrow y_1\longrightarrow x'_2, \qquad x_1\longrightarrow y_2\longrightarrow x'_1.
```

把场重排成四个已经按 $`\Psi\bar\Psi`$ 排好的收缩对：

```math
(\Psi_{a'_2}\bar\Psi_{b_1}) (\Psi_{a'_1}\bar\Psi_{b_2}) (\Psi_{c_2}\bar\Psi_{a_1}) (\Psi_{c_1}\bar\Psi_{a_2}).
```

对应编号排列为

```math
(1,5,2,7,8,3,6,4).
```

这个排列的逆序数是 $`10`$，所以符号为 $`(-1)^{10}=+1`$。收缩结果为

```math
S_{a'_2b_1}(x'_2-y_1) S_{a'_1b_2}(x'_1-y_2) S_{c_2a_1}(y_2-x_1) S_{c_1a_2}(y_1-x_2).
```

### 6.5 交换项的符号

另一种连接为

```math
x_2\longrightarrow y_1\longrightarrow x'_1, \qquad x_1\longrightarrow y_2\longrightarrow x'_2.
```

取成对顺序

```math
(\Psi_{a'_2}\bar\Psi_{b_2}) (\Psi_{a'_1}\bar\Psi_{b_1}) (\Psi_{c_2}\bar\Psi_{a_1}) (\Psi_{c_1}\bar\Psi_{a_2}),
```

编号排列是

```math
(1,7,2,5,8,3,6,4).
```

逆序数是 $`11`$，所以符号为 $`(-1)^{11}=-1`$。它与直接项恰好相差一次外部费米子配对的交换。

这里已经将每一对都排成 $`\Psi\bar\Psi`$ 的标准次序，不能再为同一换序重复乘一个负号。

## 7. 位置空间的两张连通图

【对应原稿第 10—11 页】

位置空间直接图与交换图 

![图 79](./images/fig079.png)

图 3：左图为 $`x_1\to x'_1`$、$`x_2\to x'_2`$；右图为 $`x_1\to x'_2`$、$`x_2\to x'_1`$。实线交叉处留有断开示意，那里没有相互作用顶点。只有标记 $`y_1,y_2`$ 的黑点是内部 QED 顶点。右图中 $`y_1`$ 的出、入旋量指标仍为 $`b_1,c_1`$，$`y_2`$ 的出、入指标仍为 $`b_2,c_2`$。

分别把不含外部置换符号的两个积分记为 $`G_{\mathrm d}`$、$`G_{\mathrm x}`$：

```math
\begin{aligned} G_{\mathrm d} ={}&\int i\,d^4y_1\,i\,d^4y_2\, (ieC^{\mu_1}_{b_1c_1})(ieC^{\mu_2}_{b_2c_2}) \Delta_{\mu_1\mu_2}(y_1-y_2)\\ &\quad\times S_{a'_2b_1}(x'_2-y_1)S_{c_1a_2}(y_1-x_2) S_{a'_1b_2}(x'_1-y_2)S_{c_2a_1}(y_2-x_1), \end{aligned}
```

```math
\begin{aligned} G_{\mathrm x} ={}&\int i\,d^4y_1\,i\,d^4y_2\, (ieC^{\mu_1}_{b_1c_1})(ieC^{\mu_2}_{b_2c_2}) \Delta_{\mu_1\mu_2}(y_1-y_2)\\ &\quad\times S_{a'_1b_1}(x'_1-y_1)S_{c_1a_2}(y_1-x_2) S_{a'_2b_2}(x'_2-y_2)S_{c_2a_1}(y_2-x_1). \end{aligned}
```

全部重复的内部旋量指标与 Lorentz 指标求和。最终

```math
\boxed{G_{\mathrm{conn}}=G_{\mathrm d}-G_{\mathrm x}+O(e^4).}
```

这也给出位置空间 Feynman 规则：每条费米线放 $`S`$，每条光子线放 $`\Delta`$，每个顶点放 $`ieC^\mu`$ 并积分 $`i\,d^4y`$；再乘上正确的 Wick 符号与计数因子。

## 8. LSZ 截肢：从位置空间四点函数得到散射因子

【对应原稿第 12—14 页；以下补全中间积分】

### 8.1 先把旋量指标组织成矩阵链

把第 7 节两项代入 LSZ。定义仅用于缩短外部积分书写的量

```math
\begin{aligned} \int d\mu_x &\equiv\int i\,d^4x_1\,i\,d^4x_2\,i\,d^4x'_1\,i\,d^4x'_2,\\ \Phi&=p_1x_1+p_2x_2-p'_1x'_1-p'_2x'_2,\\ \mathscr D_x &=(m^2-\partial_{x_1}^2)(m^2-\partial_{x_2}^2) (m^2-\partial_{x'_1}^2)(m^2-\partial_{x'_2}^2). \end{aligned}
```

于是

```math
\begin{aligned} &i(2\pi)^4\delta^{(4)}(p_1+p_2-p'_1-p'_2)\mathcal T_{fi}\\ ={}&\frac1{(2m)^4}\int d\mu_x\,e^{i\Phi}\mathscr D_x \int i\,d^4y_1\,i\,d^4y_2\, \Delta_{\mu_1\mu_2}(y_1-y_2)\\ &\quad\times\Big\{ \left[\bar u'_2 S(x'_2-y_1)ieC^{\mu_1}S(y_1-x_2)u_2\right] \left[\bar u'_1 S(x'_1-y_2)ieC^{\mu_2}S(y_2-x_1)u_1\right]\\ &\qquad\quad- \left[\bar u'_1 S(x'_1-y_1)ieC^{\mu_1}S(y_1-x_2)u_2\right] \left[\bar u'_2 S(x'_2-y_2)ieC^{\mu_2}S(y_2-x_1)u_1\right] \Big\}+O(e^4). \end{aligned}
```

每条费米链内部的矩阵次序不能改变。两条已经收缩成标量的完整链可以交换。

### 8.2 在壳旋量恒等式

自由方程作用于 $`u_s(\mathbf p)e^{ipx}`$，给出

```math
(i\not\!p+m)u_s(\mathbf p)=0, \qquad \not\!p\,u_s(\mathbf p)=im\,u_s(\mathbf p).
```

相应的伴随旋量满足

```math
\bar u_s(\mathbf p)\not\!p=im\bar u_s(\mathbf p).
```

因此

```math
(m-i\not\!p)u_s=2mu_s, \qquad \bar u_s(m-i\not\!p)=2m\bar u_s.
```

这正是四个外腿的 $`2m`$ 可以抵消 LSZ 中 $`(2m)^{-4}`$ 的原因。

### 8.3 截去一条入射外腿

以 $`S(y-x)u_s(\mathbf p)`$ 为例：

```math
\begin{aligned} (m^2-\partial_x^2)S(y-x) &=\int\frac{-i\,d^4k}{(2\pi)^4} \frac{(m^2+k^2)(m-i\not\!k)}{k^2+m^2-i\epsilon} e^{ik(y-x)}\\ &\longrightarrow \int\frac{-i\,d^4k}{(2\pi)^4}(m-i\not\!k)e^{ik(y-x)}. \end{aligned}
```

这里的箭头表示按照传播子分布和 LSZ 极点截肢取极限；不把有限 $`\epsilon`$ 时的比值当成严格等于 1。

然后进行外部位置积分：

```math
\begin{aligned} &\int i\,d^4x\,e^{ipx}(m^2-\partial_x^2)S(y-x)u_s(\mathbf p)\\ ={}&\int\frac{d^4k}{(2\pi)^4} (m-i\not\!k)e^{iky}u_s(\mathbf p) \int d^4x\,e^{i(p-k)x}\\ ={}&\int d^4k\,(m-i\not\!k)e^{iky}u_s(\mathbf p) \delta^{(4)}(p-k)\\ ={}&(m-i\not\!p)u_s(\mathbf p)e^{ipy} =2m\,u_s(\mathbf p)e^{ipy}. \end{aligned}
```

第一步中，外腿积分的 $`i`$ 与传播子 Fourier 测度的 $`-i`$ 相乘为 $`+1`$。

### 8.4 截去一条出射外腿

同样地，

```math
\begin{aligned} &\int i\,d^4x'\,e^{-ip'x'} \bar u_{s'}(\mathbf p')(m^2-\partial_{x'}^2)S(x'-y)\\ ={}&\int\frac{d^4k}{(2\pi)^4} \bar u_{s'}(\mathbf p')(m-i\not\!k)e^{-iky} \int d^4x'\,e^{i(k-p')x'}\\ ={}&\bar u_{s'}(\mathbf p')(m-i\not\!p')e^{-ip'y}\\ ={}&2m\,\bar u_{s'}(\mathbf p')e^{-ip'y}. \end{aligned}
```

四条外腿各产生一个 $`2m`$，故

```math
\frac{(2m)^4}{(2m)^4}=1.
```

截肢后的外腿只留下 $`u`$ 或 $`\bar u`$，不再乘外腿传播子的分母。

### 8.5 直接项的两个顶点积分

先记两条已截肢的流因子

```math
J_{22}^{\mu_1}=\bar u'_2ieC^{\mu_1}u_2, \qquad J_{11}^{\mu_2}=\bar u'_1ieC^{\mu_2}u_1.
```

直接项的剩余积分为

```math
\begin{aligned} \mathcal A_{\mathrm d} ={}&\int i\,d^4y_1\,i\,d^4y_2\, e^{i(p_2-p'_2)y_1+i(p_1-p'_1)y_2} \Delta_{\mu_1\mu_2}(y_1-y_2) J_{22}^{\mu_1}J_{11}^{\mu_2}\\ ={}&\int\frac{-i\,d^4\ell}{(2\pi)^4} \widehat\Delta_{\mu_1\mu_2}(\ell) J_{22}^{\mu_1}J_{11}^{\mu_2}\\ &\quad\times \left[\int i\,d^4y_1\,e^{i(p_2-p'_2+\ell)y_1}\right] \left[\int i\,d^4y_2\,e^{i(p_1-p'_1-\ell)y_2}\right]\\ ={}&\int\frac{-i\,d^4\ell}{(2\pi)^4} \widehat\Delta_{\mu_1\mu_2}(\ell) J_{22}^{\mu_1}J_{11}^{\mu_2}\\ &\quad\times i(2\pi)^4\delta^{(4)}(p_2-p'_2+\ell) \,i(2\pi)^4\delta^{(4)}(p_1-p'_1-\ell). \end{aligned}
```

第二个 $`\delta`$ 固定

```math
\ell=p_1-p'_1.
```

代入第一个，得到整体动量守恒：

```math
\delta^{(4)}(p_2-p'_2+p_1-p'_1) =\delta^{(4)}(p_1+p_2-p'_1-p'_2).
```

同时，$`(-i)i^2=i`$，且两个 $`(2\pi)^4`$ 与积分测度中的 $`(2\pi)^{-4}`$ 留下一个 $`(2\pi)^4`$。故

```math
\mathcal A_{\mathrm d} =i(2\pi)^4\delta^{(4)}(p_1+p_2-p'_1-p'_2) \widehat\Delta_{\mu_1\mu_2}(p_1-p'_1) J_{22}^{\mu_1}J_{11}^{\mu_2}.
```

### 8.6 交换项的两个顶点积分

交换项中，$`y_1`$ 连接 $`p_2`$ 与 $`p'_1`$，$`y_2`$ 连接 $`p_1`$ 与 $`p'_2`$。因此

```math
\begin{aligned} \mathcal A_{\mathrm x} ={}&-\int\frac{-i\,d^4\ell}{(2\pi)^4} \widehat\Delta_{\mu_1\mu_2}(\ell) (\bar u'_1ieC^{\mu_1}u_2)(\bar u'_2ieC^{\mu_2}u_1)\\ &\quad\times i(2\pi)^4\delta^{(4)}(p_2-p'_1+\ell) \,i(2\pi)^4\delta^{(4)}(p_1-p'_2-\ell)\\ ={}&-i(2\pi)^4\delta^{(4)}(p_1+p_2-p'_1-p'_2)\\ &\quad\times\widehat\Delta_{\mu_1\mu_2}(p_1-p'_2) (\bar u'_1ieC^{\mu_1}u_2)(\bar u'_2ieC^{\mu_2}u_1). \end{aligned}
```

最前面的负号是第 6 节得到的费米置换负号，在截肢过程中一直保留。

## 9. 动量空间的树级散射结果

【对应原稿第 14 页】

重新命名 Lorentz 哑指标，最终得到

```math
\boxed{ \begin{aligned} \mathcal T_{fi} ={}&\widehat\Delta_{\mu\nu}(p_1-p'_1) (\bar u'_1ieC^\mu u_1)(\bar u'_2ieC^\nu u_2)\\ &-\widehat\Delta_{\mu\nu}(p_1-p'_2) (\bar u'_2ieC^\mu u_1)(\bar u'_1ieC^\nu u_2) +O(e^4). \end{aligned}}
```

其中

```math
p_1+p_2=p'_1+p'_2, \qquad p_i^2={p'_j}^2=-m^2.
```

动量空间直接交换光子图与交换外腿图 

![图 80](./images/fig080.png)

图 4：黑色实线中部的箭头是费米流；蓝色箭头只标记内部光子四动量的选定方向。左图取 $`q_t=p_1-p'_1`$ 向右，右图取 $`q_u=p_1-p'_2`$ 向左，两图都在每个顶点满足动量守恒。图中的 $`\mathcal T_{\mathrm d}`$、$`\mathcal T_{\mathrm x}`$ 指上式两项不含外部交换负号的因子，故总和为 $`\mathcal T_{\mathrm d}-\mathcal T_{\mathrm x}`$。

如果把某条光子线的动量箭头反向，线上标签也必须改为 $`-q`$。光子不带费米流箭头；这里的蓝色箭头仅是积分变量和动量守恒的记账方式。对于本节传播子，$`\widehat\Delta_{\mu\nu}(-q)=\widehat\Delta_{\mu\nu}(q)`$。

**补充：**$`t,u`$** 的符号。** 在 $`-+++`$ 度规下，如果沿用物理上常见的 Mandelstam 变量定义，则

```math
s=-(p_1+p_2)^2, \qquad t=-(p_1-p'_1)^2=-q_t^2, \qquad u=-(p_1-p'_2)^2=-q_u^2.
```

因此不能在保持本讲度规不变时，直接把 $`q_t^2`$ 写成其他度规教材中的 $`t`$。

### 9.1 补充：验证规范参数不影响这个树级结果

定义不含耦合常数的旋量流

```math
j^\mu(p',s';p,s)=\bar u_{s'}(\mathbf p')C^\mu u_s(\mathbf p).
```

令 $`q=p-p'`$，利用入射、出射粒子具有相同质量，

```math
\begin{aligned} q_\mu j^\mu &=\bar u'(\not\!p-\not\!p')u\\ &=im\bar u'u-im\bar u'u=0. \end{aligned}
```

所以传播子中的 $`q_\mu q_\nu`$ 项与两端的在壳流相乘后消失。这个检验对直接项和交换项分别成立。

例如在 Feynman 规范中，将 $`(ie)^2=-e^2`$ 明确提出，可写为

```math
\begin{aligned} \mathcal T_{fi} ={}&-e^2\frac{(\bar u'_1C^\mu u_1)(\bar u'_2C_\mu u_2)}{q_t^2-i\epsilon}\\ &+e^2\frac{(\bar u'_2C^\mu u_1)(\bar u'_1C_\mu u_2)}{q_u^2-i\epsilon} +O(e^4). \end{aligned}
```

这里第二项的显式正号来自“费米交换负号”与 $`(ie)^2`$ 的乘积；相对于未提出顶点因子的两张图，它依然是减去交换项。

## 10. 旋量 QED 的动量空间 Feynman 规则

【对应原稿第 14—17 页；按课堂编号保留】

以下规则直接用于计算本讲定义的 $`\mathcal T`$。传播子使用抽出公共 $`-i`$ 后的核 $`\widehat S,\widehat\Delta`$，每个独立圈积分使用 $`-i\,d^4\ell/(2\pi)^4`$。

### 规则 1：内部费米线

若四动量 $`k`$ 沿费米流箭头方向取正，则内部费米线给出

```math
\boxed{\widehat S(k)=\frac{m\mathbf1-i\not\!k}{k^2+m^2-i\epsilon}.}
```

费米传播子携带两个旋量指标。它的分子依赖动量方向：$`\widehat S(-k)`$ 的分子为 $`m+i\not\!k`$，不能把 $`k`$ 反向后仍使用原来的分子。

### 规则 2：内部光子线

连接 Lorentz 指标 $`\mu,\nu`$ 的光子线给出

```math
\boxed{ \widehat\Delta_{\mu\nu}(k) =\frac1{k^2-i\epsilon} \left[g_{\mu\nu}-(1-\xi)\frac{k_\mu k_\nu}{k^2}\right]. }
```

可以自由选择光子动量的方向，但必须在各顶点一致使用该方向；反向时标签改为 $`-k`$。这与费米线上表示场收缩方向的箭头是两回事。

### 规则 3：三点相互作用顶点

每个 QED 三点顶点给出

```math
\boxed{ieC^\mu_{bc}.}
```

顶点的一段费米线进入，另一段离开，剩下一条光子线。$`b`$ 是矩阵行指标，$`c`$ 是矩阵列指标，$`\mu`$ 与光子传播子或外部光子因子收缩。此处计算的是 $`\mathcal T`$，不再对每个动量空间顶点另乘一个来自位置空间测度的 $`i`$；这些因子已在第 8 节和规则 10 中统一处理。

### 规则 4—7：四种外部费米腿

入射与出射粒子、反粒子的外腿旋量及费米流方向 

![图 81](./images/fig081.png)

**图 5 的黑点特别说明：黑点是外腿连接图中内部顶点的一端，即图的内部侧；该顶点的其他线及后续内部结构在这幅外腿示意图中省略了。没有黑点、标有 **$`p,s`$** 或 **$`p',s'`$** 的一端代表外部渐近态。这四条线段都是外腿，不是内部传播子。** 黑点不是在外部态处额外加入的相互作用：组装完整图时，内部顶点的 $`ieC^\mu`$ 按规则 3 计入一次，外腿只乘这里列出的旋量因子。

图中从下向上表示物理上的入射至出射方向。实线中部的箭头表示费米流，旁边的 $`p,-p`$ 表示按费米流方向计的四动量；反粒子的实际外部四动量仍是正能量的 $`p`$，并不是负能量粒子。

**规则 4：出射 **$`b`$** 型粒子。** 四动量 $`p'`$、自旋 $`s'`$ 的外腿给出行旋量

```math
\bar u_{s'}(\mathbf p').
```

费米流从内部顶点指向外部态，与物理出射动量同向。

**规则 5：入射 **$`b`$** 型粒子。** 四动量 $`p`$、自旋 $`s`$ 的外腿给出列旋量

```math
u_s(\mathbf p).
```

费米流从外部态指向内部顶点，与物理入射动量同向。

**规则 6：出射 **$`d`$** 型反粒子。** 四动量 $`p'`$、自旋 $`s'`$ 的外腿给出列旋量

```math
v_{s'}(\mathbf p')=u_{s'}^*(\mathbf p').
```

费米流从外部态指向内部顶点，与物理出射方向相反，因此沿箭头的动量标为 $`-p'`$。

**规则 7：入射 **$`d`$** 型反粒子。** 四动量 $`p`$、自旋 $`s`$ 的外腿给出行旋量

```math
\bar v_s(\mathbf p)=v_s^\dagger(\mathbf p)iC^0.
```

费米流从内部顶点指向外部态，与物理入射方向相反，因此沿箭头的动量标为 $`-p`$。

这里 $`b,d`$ 代表同一个 Dirac 场的粒子与反粒子。例如选定该场描述电子时，其反粒子是正电子；也可以对另一种带电 Dirac 场建立同样的规则。不同物种的外腿是否允许交换连接，要由理论中的顶点及物种守恒决定。

### 规则 8：沿每条连续费米线组织矩阵乘积

在公式从左往右的书写次序中，沿费米流箭头的反方向读取整条线：

```math
\bar u\ \text{或}\ \bar v \quad\times\quad \text{依次经过的顶点与内部传播子} \quad\times\quad u\ \text{或}\ v.
```

等价地，矩阵实际作用于列旋量时从右往左计算，作用次序沿费米流方向。比如某条线由入射 $`u`$ 出发，依次经过顶点 $`\nu`$、传播子 $`\widehat S(k)`$、顶点 $`\mu`$，最终到出射 $`\bar u'`$，其因子为

```math
\bar u'\,(ieC^\mu)\widehat S(k)(ieC^\nu)u.
```

不能任意交换 $`C^\mu`$、$`\widehat S(k)`$、$`C^\nu`$ 的顺序。闭合费米线没有外部 $`u,v`$，按规则 12 对矩阵链取迹。

### 规则 9：每个顶点满足四动量守恒

在每个顶点，流入的四动量之和等于流出的四动量之和。先统一指定所有内部线动量方向，再写守恒方程。

例如图 4 左端顶点满足

```math
p_1=p'_1+q_t,
```

右端顶点满足

```math
p_2+q_t=p'_2.
```

两式相加就是整体守恒 $`p_1+p_2=p'_1+p'_2`$。

### 规则 10：独立圈动量积分

按照此前笔记的编号约定，令 $`N_0`$ 为内部相互作用顶点数，$`N_1`$ 为内部边数，$`N_2`$ 为独立圈数，$`N_3`$ 为连通块数。这里用于圈数计算的图已不计外部开放线段。拓扑关系为

```math
N_2=N_1-N_0+N_3.
```

每个独立圈动量贡献

```math
\boxed{\prod_{r=1}^{N_2}\int\frac{-i\,d^4\ell_r}{(2\pi)^4}.}
```

树图的 $`N_2=0`$，没有独立圈积分。图 4 中，截肢后有两个内部顶点、一条内部光子线、一个连通块，因此

```math
N_0=2,\quad N_1=1,\quad N_3=1, \qquad N_2=1-2+1=0.
```

**补充：为什么测度包含 **$`-i`$**？** 对一张连通的已截肢图，所有内部传播子的 Fourier 测度贡献 $`(-i)^{N_1}`$，位置空间顶点积分贡献 $`i^{N_0}`$。由 $`N_2=N_1-N_0+1`$，

```math
(-i)^{N_1}i^{N_0}=i(-i)^{N_2}.
```

抽出散射振幅定义中的整体 $`i`$ 后，每个独立圈恰好留下一个 $`-i`$。顶点位置积分还产生动量守恒 $`\delta`$，消去非独立动量后，留下上述圈积分以及整体的 $`(2\pi)^4\delta^{(4)}`$。

### 规则 11：外部费米子配对的置换符号

每张图带有由外部费米路径连接方式决定的符号 $`\sigma=\pm1`$。在固定的外部态排列约定下，以直接配对为正，交换一次相同外部费米子的连接产生负号：

外部费米子直接配对与交换配对的相对符号 

![图 82](./images/fig082.png)

图 6：左边 $`1\to1'`$、$`2\to2'`$ 的配对取 $`\sigma=+1`$；右边 $`1\to2'`$、$`2\to1'`$ 取 $`\sigma=-1`$。这里省略所有内部光子和顶点，仅显示配对关系。负号由外腿排列的奇偶性决定，不是由平面绘图中线条交点的数目决定。

### 规则 12：每个闭合费米圈额外给出 $`-1`$

若图中有 $`N_{\mathrm F}`$ 个闭合费米圈，还要乘

```math
(-1)^{N_{\mathrm F}}.
```

每个闭合圈中的旋量指标作循环收缩，形成矩阵迹。例如一个含两个光子顶点的闭合费米圈，其旋量部分具有结构

```math
-\operatorname{tr}\left[ ieC^\mu\widehat S(k)ieC^\nu\widehat S(k+q) \right],
```

其中动量需按所选流向一致定义，完整图还要计入圈积分及其他线因子。

**补充。** $`N_{\mathrm F}`$ 是闭合费米圈数，$`N_2`$ 是独立动量圈数；二者含义不同，不能把每个独立圈一律都乘一个费米负号。外部置换的 $`\sigma`$ 与闭合费米圈的 $`(-1)^{N_{\mathrm F}}`$ 也是两个分别计入的来源。

### 规则 13：外部光子

原稿在此注明：入射、出射光子的 Feynman 规则以后介绍。本次完整推导的是有外部 Dirac 粒子的过程，不把后续光子 LSZ 内容混入这一步。

### 规则 14：对不同图求和

固定外部粒子的物种、动量、自旋和排列后，对所有允许的、拓扑及外腿连接方式不同的图求和，得到该过程相应微扰阶数的 $`\mathcal T`$。不计与外部过程分离的真空泡；对连通散射因子只保留与所讨论过程相应的连通图。

每张图的计数权重由展开中的阶乘和 Wick 收缩数决定。本次两张树图中，该权重都是 $`2/2!=1`$；这个结论不能直接推广成所有高阶图都没有对称因子。

### 规则 15：恢复整体动量守恒因子

最后，连通散射矩阵元是

```math
\boxed{ \langle f,\mathrm{out}|i,\mathrm{in}\rangle_{\mathrm{conn}} =i(2\pi)^4\delta^{(4)}\left( \sum_{\mathrm{in}}p-\sum_{\mathrm{out}}p' \right)\mathcal T_{fi}. }
```

若要讨论完整 $`S`$ 矩阵，还应加上无散射的恒等部分及相应的费米反对称化；本次推导中的 $`\mathcal T`$ 对应去掉这些部分后的相互作用散射贡献。

## 11. 本次整理的记号校正与原稿对应

本次没有把正文压缩成规则清单；各页的内容对应如下：

| 手稿页码 | 本文内容 |
| --- | --- |
| 1—2 | 第 1—2 节：QED 拉格朗日量、自由模展开、守恒荷、单粒子矩阵元与质量壳投影 |
| 3 | 第 3 节：$`b+b\to b+b`$ 的 LSZ 公式及旋量指标 |
| 4—5 | 第 4 节和第 5.1 节：自由费米/光子传播子与四点路径积分 |
| 6—7 | 第 5 节和第 6.1 节：真空泡、不连通项、相互作用展开与二阶连通项 |
| 8—10 | 第 6 节：Grassmann 换序、顶点阶乘抵消、直接与交换收缩 |
| 11 | 第 7 节及图 1、图 3：位置空间图与规则 |
| 12—13 | 第 8 节：代入 LSZ、在壳旋量、截肢和动量守恒积分 |
| 14 | 第 9 节及第 10 节开头：树级散射因子与内部线规则 |
| 15 | 第 10 节规则 3—7：顶点、粒子和反粒子的四种外腿 |
| 16—17 | 第 10 节规则 8—15：矩阵链、圈积分、费米符号、图求和及散射振幅 |

需要特别保留的校正为：

1. 单粒子产生项含 $`e^{-ipx}`$；在统一的 Fourier 定义下，相关质量壳投影用 $`\widetilde\Psi(-k)`$ 与 $`\widetilde{\bar\Psi}(-k)`$。

2. $`\mathcal T`$ 与时间排序 $`\mathrm T`$ 分开；$`C^\mu`$、$`-+++`$ 度规、$`i\epsilon`$ 以及老师的 $`-i`$ Fourier 测度保持一致。达朗贝尔算符统一写成 $`\partial^2`$，涉及外腿坐标时写成 $`\partial_{x_i}^2`$。

3. 直接图减去交换图。负号已由八个费米场的置换导出，不再凭绘图外观额外添加。

4. 真空泡被归一化分母抵消，但两条独立传播线构成的不连通四点项仍需另行区分。

5. 图 5 的黑点是外腿接入内部顶点的一端；四条线仍是外腿，外腿旋量与内部顶点因子分别计入。

6. 光子动量箭头反向时，标记同时改为负动量；反粒子的费米流与其正能量物理动量方向相反。

本文的补充推导包括：Fourier 自变量校正的来源、费米置换逆序数、四条外腿的逐步截肢、两个顶点积分的 $`i`$ 与 $`(2\pi)^4`$ 因子、树级规范参数消失，以及圈积分测度的拓扑解释。

## 12. 文件与图片使用说明

本文使用语雀常用的行内 <code>&#36;...&#36;</code> 和独立行 <code>&#36;&#36;...&#36;&#36;</code> 公式格式。图片以相对路径 figures/fig-1.png 等插入；请保留 Markdown 与 figures 文件夹的相对位置。若语雀导入时没有自动上传本地相对路径图片，可按对应图号手动插入附带 PNG。

图形源文件为同目录下的 Feynman_20261209.tex，可继续修改并用 TikZ 编译；所附图集 PDF 提供矢量版本。它们都是根据本次笔记重新绘制的图形，不是手稿或讲义的截图。

参考材料：本次《QFT Note 20261209.pdf》第 1—17 页；《檀时纳 笔记.pdf》第 97—105 页（PDF 文件页序）。
