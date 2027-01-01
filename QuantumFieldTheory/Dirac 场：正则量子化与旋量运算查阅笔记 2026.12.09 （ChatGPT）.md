# Dirac 场：正则量子化与旋量运算查阅笔记 2026.12.09 （ChatGPT）

依据《合并后的QFT讲义.pdf》的 **PDF 文件页序第 104—125 页**整理。这里按计算需要重排，而非逐页转写：直接从 Dirac 拉格朗日量做正则量子化，再汇总旋量运算；最后说明与老师 Majorana 构造的对应。保留 $`-+++`$ 度规、$`C^\mu`$ 和 $`\partial^2`$，将老师的 $`u^*`$、$`u^\dagger iC^0`$、$`u^TiC^0`$ 统一写成 $`v,\bar u,\bar v`$。传播子与散射外腿部分为衔接后续课程的补充。

## 查阅入口

| 要解决的问题 | 查阅位置 |
| --- | --- |
| 正则动量、等时反对易关系、Hamiltonian | 第 2 节 |
| 场展开，如何从场提取产生/湮灭算符 | 第 3 节 |
| $`u,v,\bar u,\bar v`$ 的方程、归一化、正交性 | 第 4 节 |
| 自旋求和、投影算符、Gordon 恒等式 | 第 5 节 |
| 能量为何为正、粒子反粒子的荷为何相反 | 第 6 节 |
| 场作用于真空、散射外腿 | 第 7 节 |
| 时空反对易关系、费米传播子 | 第 8 节 |
| 老师的两套 Majorana 算符如何变成 $`b,d`$ | 第 9 节 |
| 与常见 $`\gamma^\mu`$ 教材换算 | 第 10 节 |
| 第 118 页较少使用的旋量恒等式 | 附录 A |

## 1. 约定：先固定符号，之后不混用

```math
g_{\mu\nu}=\operatorname{diag}(-1,+1,+1,+1), \qquad p\cdot x=-Et+\mathbf p\cdot\mathbf x, \qquad E=E_{\mathbf p}=\sqrt{\mathbf p^2+m^2}.
```

```math
p^\mu=(E,\mathbf p),\quad p_\mu=(-E,\mathbf p),\quad p^2=-m^2,\qquad \widetilde{dp}=\frac{d^3\mathbf p}{(2\pi)^3 2E_{\mathbf p}}.
```

```math
\{C^\mu,C^\nu\}=2g^{\mu\nu}\mathbf1, \qquad \not\!p\equiv C^\mu p_\mu, \qquad \not\!\partial=C^\mu\partial_\mu, \qquad \partial^2=\partial_\mu\partial^\mu.
```

定义

```math
\beta=iC^0,\qquad \alpha^i=-C^0C^i, \qquad \bar\Psi=\Psi^\dagger\beta.
```

它们满足

```math
\beta^\dagger=\beta,\quad \beta^2=1,\quad (\alpha^i)^\dagger=\alpha^i,\quad \{\alpha^i,\alpha^j\}=2\delta^{ij},\quad \{\alpha^i,\beta\}=0.
```

老师的实矩阵表示满足 $`C^{\mu *}=C^\mu`$，$`(C^0)^\dagger=-C^0`$、$`(C^i)^\dagger=C^i`$。后面除特别声明外，公式不需要代入矩阵的具体分量。

**四种旋量的定义：** $`u_s(\mathbf p),v_s(\mathbf p)`$ 是普通复数列向量；

```math
\bar u_s=u_s^\dagger\beta,\qquad \bar v_s=v_s^\dagger\beta
```

是行向量。它们不是产生湮灭算符，也不是 Grassmann 变量。

在老师的实表示及相位选择下，可以令

```math
v_s(\mathbf p)=u_s^*(\mathbf p).
```

于是记号字典为

| 老师写法 | 本文写法 |
| --- | --- |
| $`u_s`$ | $`u_s`$ |
| $`u_s^*`$ | $`v_s`$ |
| $`u_s^\dagger iC^0`$ | $`\bar u_s`$ |
| $`u_s^T iC^0`$ | $`\bar v_s`$ |
| $`u_s^T`$ | $`v_s^\dagger`$，不是 $`\bar v_s`$ |

换矩阵表示后，最后一条 $`v=u^*`$ 一般不再成立；此时仍可使用全部 $`u,v,\bar u,\bar v`$ 的表示无关关系。本文讨论 $`m>0`$；含 $`1/m`$ 的投影公式不能直接用于无质量极限。

## 2. 从拉格朗日量进行正则量子化

### 2.1 方程与单粒子 Hamiltonian

自由 Dirac 拉格朗日量是

```math
\mathcal L=-\bar\Psi(\not\!\partial+m)\Psi =i\Psi^\dagger\partial_t\Psi-\Psi^\dagger h_D\Psi, \qquad h_D=-i\boldsymbol\alpha\cdot\boldsymbol\nabla+\beta m.
```

将 $`\Psi,\bar\Psi`$ 作为独立变量变分，得到

```math
(\not\!\partial+m)\Psi=0, \qquad (\partial_\mu\bar\Psi)C^\mu-m\bar\Psi=0.
```

第一式也就是

```math
i\partial_t\Psi=h_D\Psi.
```

左乘 $`(\not\!\partial-m)`$ 可得

```math
(\partial^2-m^2)\Psi=0.
```

所以每个分量满足 Klein–Gordon 方程，但 Dirac 方程还关联四个分量，不能把它们当成四个独立复标量场。

### 2.2 正则动量与约束

对一阶时间导数的作用量，采用使动能项写成 $`i\Psi^\dagger\dot\Psi`$ 的 Grassmann 微分约定，

```math
\Pi_\Psi=i\Psi^\dagger,\qquad \Pi_{\Psi^\dagger}=0.
```

**这里存在约束。** $`\Pi_\Psi-i\Psi^\dagger=0`$ 与 $`\Pi_{\Psi^\dagger}=0`$ 表明，不能把 $`\Psi,\Psi^\dagger`$ 及其共轭动量全部当成独立的普通正则变量。严格做法是处理费米二类约束并采用 Dirac 括号；其量子化结果就是下面的等时 CAR。

```math
\boxed{\{\Psi_a(t,\mathbf x),\Psi_b^\dagger(t,\mathbf y)\} =\delta_{ab}\delta^{(3)}(\mathbf x-\mathbf y).}
```

```math
\{\Psi_a(t,\mathbf x),\Psi_b(t,\mathbf y)\}=0, \qquad \{\Psi_a^\dagger(t,\mathbf x),\Psi_b^\dagger(t,\mathbf y)\}=0.
```

也可写成

```math
\{\Psi_a(t,\mathbf x),\bar\Psi_b(t,\mathbf y)\} =\beta_{ab}\delta^{(3)}(\mathbf x-\mathbf y).
```

因此 $`\Psi`$** 与 **$`\Psi^\dagger`$** 的等时反对易子给单位矩阵，而 **$`\Psi`$** 与 **$`\bar\Psi`$** 的给 **$`\beta`$。

这里把费米反对易关系作为正则量子化输入；老师第 104—110 页则先利用相对论协变性、局域性及正性等条件，讨论为什么应采用反对易关系。两条叙述路线的出发点不同，不能说一阶拉格朗日量本身已独立证明自旋统计定理。

### 2.3 多体 Hamiltonian 与 Heisenberg 方程

```math
H=\int d^3\mathbf x\,\Psi^\dagger h_D\Psi =\int d^3\mathbf x\,\Psi^\dagger iC^0(C^i\partial_i+m)\Psi.
```

利用奇算符的恒等式

```math
[AB,C]=A\{B,C\}-\{A,C\}B
```

及等时 CAR，得到

```math
[\Psi(t,\mathbf x),H]=h_D\Psi(t,\mathbf x).
```

于是 $`i\partial_t\Psi=[\Psi,H]`$ 正好恢复 Dirac 方程。**基本费米场之间用反对易子；场与偶算符 **$`H,Q,P^\mu`$** 的生成关系仍用普通对易子。**

## 3. 模展开与产生湮灭算符

### 3.1 两个展开式一起记

```math
\boxed{\Psi(x)=\sum_s\int\widetilde{dp}\, \left[b_s(\mathbf p)u_s(\mathbf p)e^{ipx} +d_s^\dagger(\mathbf p)v_s(\mathbf p)e^{-ipx}\right].}
```

```math
\boxed{\bar\Psi(x)=\sum_s\int\widetilde{dp}\, \left[b_s^\dagger(\mathbf p)\bar u_s(\mathbf p)e^{-ipx} +d_s(\mathbf p)\bar v_s(\mathbf p)e^{ipx}\right].}
```

在 $`-+++`$ 约定下，$`e^{ipx}=e^{-iEt+i\mathbf p\cdot\mathbf x}`$ 是正频率部分。因此 $`\Psi`$ **湮灭粒子、产生反粒子**；$`\bar\Psi`$ **产生粒子、湮灭反粒子**。

负频率项不是一个物理负能量粒子。量子化后，其系数 $`d^\dagger`$ 产生能量 $`+E`$ 的反粒子。

### 3.2 固定时刻提取算符

以下都是固定 $`t`$ 的三维积分，指数仍含完整的 $`p\cdot x`$：

```math
\begin{aligned} b_s(\mathbf p)&=\int d^3\mathbf x\,e^{-ipx}u_s^\dagger(\mathbf p)\Psi(x),\\ b_s^\dagger(\mathbf p)&=\int d^3\mathbf x\,e^{ipx}\Psi^\dagger(x)u_s(\mathbf p),\\ d_s^\dagger(\mathbf p)&=\int d^3\mathbf x\,e^{ipx}v_s^\dagger(\mathbf p)\Psi(x),\\ d_s(\mathbf p)&=\int d^3\mathbf x\,e^{-ipx}\Psi^\dagger(x)v_s(\mathbf p). \end{aligned}
```

例如提取 $`b_s`$ 时，$`b_r`$ 项的空间积分产生 $`(2\pi)^3\delta^{(3)}(\mathbf q-\mathbf p)`$，再由 $`u_s^\dagger u_r=2E\delta_{sr}`$ 抵消测度中的 $`2E`$。$`d_r^\dagger`$ 项则产生 $`\delta^{(3)}(\mathbf q+\mathbf p)`$，并被

```math
u_s^\dagger(\mathbf p)v_r(-\mathbf p)=0
```

消去。这里必须注意是 **相反三动量**。

### 3.3 算符 CAR

```math
\boxed{\{b_s(\mathbf p),b_r^\dagger(\mathbf q)\} =\{d_s(\mathbf p),d_r^\dagger(\mathbf q)\} =(2\pi)^3 2E_{\mathbf p}\delta_{sr}\delta^{(3)}(\mathbf p-\mathbf q).}
```

其余反对易子全部为零，包括 $`\{b,d\}`$、$`\{b,d^\dagger\}`$ 和两种产生算符之间的反对易子。$`d`$ 不是 $`b^\dagger`$。

例如由投影式直接算

```math
\begin{aligned} \{b_s(\mathbf p),b_r^\dagger(\mathbf q)\} &=\int d^3\mathbf x\,e^{i(q-p)x}u_s^\dagger(\mathbf p)u_r(\mathbf q)\\ &=(2\pi)^3 2E_{\mathbf p}\delta_{sr}\delta^{(3)}(\mathbf p-\mathbf q). \end{aligned}
```

本文采用协变归一化。若其他教材将场展开写成 $`d^3p/\sqrt{2E}`$，其算符 CAR 通常没有 $`2E`$；两套规范不能混用。

## 4. 四种旋量的核心运算

### 4.1 在壳方程

把两个平面波分别代入 Dirac 方程：

```math
(i\not\!p+m)u_s=0,\qquad (-i\not\!p+m)v_s=0.
```

等价地，四条最常用关系为

```math
\boxed{ \begin{aligned} \not\!p\,u_s&=+im u_s,&\bar u_s\not\!p&=+im\bar u_s,\\ \not\!p\,v_s&=-im v_s,&\bar v_s\not\!p&=-im\bar v_s. \end{aligned}}
```

伴随关系可由 $`(\not\!p)^\dagger=-\beta\not\!p\beta`$ 推出。注意取 dagger 会把 $`i`$ 共轭，不能只把列向量横过来。

### 4.2 归一化与两种不同的正交性

**相同三动量的正定内积：**

```math
u_r^\dagger(\mathbf p)u_s(\mathbf p)=2E\delta_{rs},\qquad v_r^\dagger(\mathbf p)v_s(\mathbf p)=2E\delta_{rs}.
```

**相同三动量的 Dirac 双线性：**

```math
\boxed{ \bar u_r u_s=2m\delta_{rs},\quad \bar v_r v_s=-2m\delta_{rs},\quad \bar u_r v_s=\bar v_r u_s=0. }
```

最后的正交性也可直接推导：

```math
im\bar u_rv_s=(\bar u_r\not\!p)v_s =\bar u_r(\not\!p v_s)=-im\bar u_rv_s.
```

因为 $`m>0`$，得到 $`\bar u_rv_s=0`$。

**相反三动量的正定内积：**

```math
u_r^\dagger(\mathbf p)v_s(-\mathbf p)=0, \qquad v_r^\dagger(\mathbf p)u_s(-\mathbf p)=0.
```

一般不能把它写成 $`u_r^\dagger(\mathbf p)v_s(\mathbf p)=0`$。原因是同一个单粒子 Hamiltonian $`h_D(\mathbf p)`$ 的正、负能量本征向量是 $`u(\mathbf p)`$ 和 $`v(-\mathbf p)`$。

这里的 $`-\mathbf p`$ 只反转空间动量，四动量仍为 $`(E,-\mathbf p)`$；它不同于 $`-p^\mu=(-E,-\mathbf p)`$。

### 4.3 需要具体分量时怎样构造

老师的静止旋量是

```math
u_+(\mathbf0)=\sqrt{\frac m2}\begin{pmatrix}1\\-i\\1\\i\end{pmatrix}, \qquad u_-(\mathbf0)=\sqrt{\frac m2}\begin{pmatrix}-1\\-i\\1\\-i\end{pmatrix}, \qquad v_s(\mathbf0)=u_s^*(\mathbf0).
```

用无旋转 boost，可把第 117 页较长的分量式压缩为

```math
B(\mathbf p)=\frac{E+m+\boldsymbol\alpha\cdot\mathbf p}{\sqrt{2m(E+m)}}, \qquad u_s(\mathbf p)=B(\mathbf p)u_s(\mathbf0),\quad v_s(\mathbf p)=B(\mathbf p)v_s(\mathbf0).
```

老师的实表示使 $`B`$ 为实矩阵，故这种选择保持 $`v=u^*`$。多数不指定极化的计算，用下一节的自旋求和即可，不必代入四分量。

## 5. 自旋求和、投影与双线性

### 5.1 最重要的两个外积公式

```math
\boxed{\sum_s u_s(\mathbf p)\bar u_s(\mathbf p)=m\mathbf1-i\not\!p,}
```

```math
\boxed{\sum_s v_s(\mathbf p)\bar v_s(\mathbf p)=-m\mathbf1-i\not\!p.}
```

左边是 $`4\times4`$ **外积矩阵**；$`\bar u_su_s`$ 则是标量。不要把外积和内积交换。

推导思路：$`\not\!p`$ 的两组本征值为 $`+im,-im`$，对应的投影算符是

```math
P_u(p)=\frac{m-i\not\!p}{2m},\qquad P_v(p)=\frac{m+i\not\!p}{2m}.
```

```math
P_u^2=P_u,\quad P_v^2=P_v,\quad P_uP_v=0,\quad P_u+P_v=1.
```

由 $`\bar uu=2m`$、$`\bar vv=-2m`$，

```math
P_u=\frac1{2m}\sum_su_s\bar u_s, \qquad P_v=-\frac1{2m}\sum_sv_s\bar v_s.
```

这些是协变的代数投影，不应未经区分就当成普通 dagger 内积下的 Hermitian 投影。固定三动量的 Hermitian 能量投影为

```math
\Lambda_+(\mathbf p)=\frac{E+h_D(\mathbf p)}{2E} =\frac1{2E}\sum_su_s(\mathbf p)u_s^\dagger(\mathbf p),
```

```math
\Lambda_-(\mathbf p)=\frac{E-h_D(\mathbf p)}{2E} =\frac1{2E}\sum_sv_s(-\mathbf p)v_s^\dagger(-\mathbf p).
```

因此等时 CAR 所需的完备性是

```math
\boxed{\sum_s\left[u_s(\mathbf p)u_s^\dagger(\mathbf p) +v_s(-\mathbf p)v_s^\dagger(-\mathbf p)\right]=2E\mathbf1.}
```

将模展开代入 $`\{\Psi(x),\Psi^\dagger(y)\}`$，在反粒子项中换变量 $`\mathbf p\to-\mathbf p`$，便由此式得到 $`\delta^{(3)}(\mathbf x-\mathbf y)\mathbf1`$。

### 5.2 同动量的矢量双线性

```math
\bar u_r(\mathbf p)C^\mu u_s(\mathbf p) =-2ip^\mu\delta_{rs}, \qquad \bar v_r(\mathbf p)C^\mu v_s(\mathbf p) =-2ip^\mu\delta_{rs}.
```

两者符号相同。反粒子电荷相反来自正常排序后的算符结构，不是要求这两个普通旋量双线性相反。

### 5.3 Gordon 恒等式

令 $`q=p'-p`$、$`P=p'+p`$，并用老师的自旋生成元

```math
S^{\mu\nu}=-\frac i4[C^\mu,C^\nu].
```

同质量在壳旋量满足

```math
\boxed{2m\bar u(p')C^\mu u(p) =-i\bar u(p')\left[P^\mu-2iS^{\mu\nu}q_\nu\right]u(p),}
```

```math
\boxed{2m\bar v(p')C^\mu v(p) =+i\bar v(p')\left[P^\mu-2iS^{\mu\nu}q_\nu\right]v(p).}
```

自旋指标可任意指定，这里省略以免混杂。推导只需要

```math
\not\!p'C^\mu+C^\mu\not\!p =P^\mu-2iS^{\mu\nu}q_\nu.
```

在两端夹 $`\bar u',u`$，左边等于 $`2im\bar u'C^\mu u`$；夹 $`\bar v',v`$ 则等于 $`-2im\bar v'C^\mu v`$。这也说明两种 Gordon 公式为什么相差一个符号。

### 5.4 自旋求和化成迹

定义任意旋量矩阵的 Dirac 伴随

```math
\overline\Gamma=\beta\Gamma^\dagger\beta.
```

于是

```math
(\bar u'\Gamma u)^*=\bar u\overline\Gamma u',
```

```math
\sum_{s,s'}|\bar u_{s'}(p')\Gamma u_s(p)|^2 =\operatorname{tr}\left[ (m-i\not\!p')\Gamma(m-i\not\!p)\overline\Gamma \right].
```

若相应外腿为 $`v`$，把该腿的自旋和替换为 $`-m-i\not\!p`$。这个求和公式尚未除以初态自旋数；求非极化散射截面时通常还要做初态平均。

## 6. 四动量、守恒荷与 Fock 空间

### 6.1 正常排序前后

老师第 124 页的场表达式是

```math
P^\mu=-i\int d^3\mathbf x\,\Psi^\dagger\partial^\mu\Psi.
```

$`\mu=0`$ 时 $`\partial^0=-\partial_t`$，用方程可还原 $`H`$。代入展开得到

```math
P^\mu=\sum_s\int\widetilde{dp}\,p^\mu \left[b_s^\dagger b_s-d_sd_s^\dagger\right].
```

利用 $`dd^\dagger=\{d,d^\dagger\}-d^\dagger d`$，正常排序并去掉真空常数后，

```math
\boxed{{:P^\mu:}=\sum_s\int\widetilde{dp}\,p^\mu \left[b_s^\dagger b_s+d_s^\dagger d_s\right].}
```

粒子、反粒子的能量都为 $`+E`$。$`h_D`$ 的负频率解不意味着量子场论中存在可以无限填充的物理负能量激发。

### 6.2 为什么荷相反

定义去掉真空常数的数荷

```math
Q=\int d^3\mathbf x\,{:\Psi^\dagger\Psi:}.
```

代入模展开，排序前两项是 $`b^\dagger b+dd^\dagger`$，所以

```math
\boxed{Q=\sum_s\int\widetilde{dp}\, \left[b_s^\dagger b_s-d_s^\dagger d_s\right].}
```

因此 $`H`$ 数“粒子数加反粒子数”，而 $`Q`$ 数“粒子数减反粒子数”。一般相互作用中守恒的是差，不必是两类数目各自守恒。

```math
[Q,\Psi]=-\Psi,\qquad [Q,\bar\Psi]=+\bar\Psi, \qquad [Q,H]=0,
```

```math
e^{i\theta Q}\Psi e^{-i\theta Q}=e^{-i\theta}\Psi.
```

可取对应的守恒流

```math
j^\mu=i\bar\Psi C^\mu\Psi,\qquad j^0=\Psi^\dagger\Psi, \qquad \partial_\mu j^\mu=0.
```

物理电荷是所选单位电荷乘 $`Q`$。若将 $`b`$ 型解释为电子，应选电子的负电荷作为该单位，不能把 $`Q=+1`$ 直接读成正电荷。

### 6.3 真空和单粒子态

```math
b_s(\mathbf p)|0\rangle=d_s(\mathbf p)|0\rangle=0,
```

```math
|p,s,b\rangle=b_s^\dagger(\mathbf p)|0\rangle, \qquad |p,s,d\rangle=d_s^\dagger(\mathbf p)|0\rangle.
```

```math
\langle p,r,a|q,s,a'\rangle =(2\pi)^3 2E_{\mathbf p}\delta^{(3)}(\mathbf p-\mathbf q) \delta_{rs}\delta_{aa'}.
```

每个固定三动量有两种粒子自旋态及两种反粒子自旋态，共四种单粒子激发。正规化到盒子或波包后的每个费米模式只能占据 0 或 1 个粒子，来自 $`(b^\dagger)^2=(d^\dagger)^2=0`$。

```math
[H,b_s^\dagger]=E b_s^\dagger,\quad [H,d_s^\dagger]=E d_s^\dagger,\quad [Q,b_s^\dagger]=b_s^\dagger,\quad [Q,d_s^\dagger]=-d_s^\dagger.
```

## 7. 场矩阵元与四种外腿〔补充〕

由展开直接得到四条非零矩阵元：

```math
\begin{aligned} \langle0|\Psi(x)|p,s,b\rangle&=u_s(\mathbf p)e^{ipx},\\ \langle p,s,b|\bar\Psi(x)|0\rangle&=\bar u_s(\mathbf p)e^{-ipx},\\ \langle p,s,d|\Psi(x)|0\rangle&=v_s(\mathbf p)e^{-ipx},\\ \langle0|\bar\Psi(x)|p,s,d\rangle&=\bar v_s(\mathbf p)e^{ipx}. \end{aligned}
```

这给出外腿字典：

| 外部态 | 截肢后旋量 |
| --- | --- |
| 入射粒子 | $`u`$ |
| 出射粒子 | $`\bar u`$ |
| 入射反粒子 | $`\bar v`$ |
| 出射反粒子 | $`v`$ |

矩阵链始终是“行旋量—矩阵—列旋量”。例如粒子散射是 $`\bar u'\Gamma u`$，粒子反粒子湮灭可以出现 $`\bar v\Gamma u`$。$`\Psi|0\rangle`$ 含反粒子而不是粒子，不能只凭“$`\Psi`$ 是粒子场”判断外腿。

## 8. 时空反对易关系与传播子〔与后续课程衔接〕

### 8.1 自旋统计与局域性的结果

定义标量分布

```math
K(x)=\int\widetilde{dp}\,[e^{ipx}-e^{-ipx}].
```

由模展开和自旋和，

```math
\begin{aligned} \{\Psi_a(x),\bar\Psi_b(y)\} &=\int\widetilde{dp}\, \left[(m-i\not\!p)_{ab}e^{ip(x-y)} +(-m-i\not\!p)_{ab}e^{-ip(x-y)}\right]\\ &=(m-\not\!\partial_x)_{ab}K(x-y). \end{aligned}
```

类空间隔 $`(x-y)^2>0`$ 时为零。这是讲义第 104—110 页讨论的局域性在模展开中的体现。费米场本身在类空处分离时反对易；由适当偶数个费米场构成的局域可观测量满足相应的类空对易性。

### 8.2 时间排序的负号

```math
S_{ab}(x-y)=\langle0|\mathrm T\Psi_a(x)\bar\Psi_b(y)|0\rangle,
```

```math
\begin{aligned} S(x)= {}&\theta(x^0)\int\widetilde{dp}\,(m-i\not\!p)e^{ipx}\\ &-\theta(-x^0)\int\widetilde{dp}\,(-m-i\not\!p)e^{-ipx}. \end{aligned}
```

第二项外面的负号来自时间排序时交换两个费米场。将正、负频率部分合并为四维积分，

```math
\boxed{S(x)=\int\frac{-i\,d^4k}{(2\pi)^4} \frac{m-i\not\!k}{k^2+m^2-i\epsilon}e^{ikx}.}
```

```math
(\not\!\partial+m)S(x)=-i\delta^{(4)}(x)\mathbf1.
```

这里沿用课堂把 $`-i`$ 放在 Fourier 测度中的约定。若使用普通 $`d^4k/(2\pi)^4`$ 测度，完整动量传播子要包含这一个 $`-i`$。

## 9. 与老师 Majorana 构造的关系

### 9.1 两个实场合成一个复场

取同质量的两个独立 Majorana 场，满足

```math
\{\varphi_a,\varphi_b\}_{t}=\delta_{ab}\delta^{(3)},\quad \{\zeta_a,\zeta_b\}_{t}=\delta_{ab}\delta^{(3)},\quad \{\varphi_a,\zeta_b\}_{t}=0.
```

令

```math
\Psi=\frac{\varphi+i\zeta}{\sqrt2}.
```

则

```math
\{\Psi_a,\Psi_b^\dagger\}_{t} =\frac12(\{\varphi_a,\varphi_b\}_{t}+\{\zeta_a,\zeta_b\}_{t}) =\delta_{ab}\delta^{(3)},
```

```math
\{\Psi_a,\Psi_b\}_{t} =\frac12(\{\varphi_a,\varphi_b\}_{t}-\{\zeta_a,\zeta_b\}_{t})=0.
```

这正好回到第 2 节的 Dirac 等时 CAR。

### 9.2 模算符的变换

把两个 Majorana 场的湮灭算符记成 $`a_s,c_s`$，以免与最终的 $`b_s`$ 混淆，则

```math
b_s=\frac{a_s+ic_s}{\sqrt2},\qquad d_s=\frac{a_s-ic_s}{\sqrt2}, \qquad d_s^\dagger=\frac{a_s^\dagger+ic_s^\dagger}{\sqrt2}.
```

组合两个场的模展开，就得到第 3 节 $`bu+d^\dagger v`$ 的形式。每个 Majorana 场只有一套独立产生湮灭算符；Dirac 场有独立的粒子、反粒子两套。

在自由同质量情形下，

```math
H_D=H_\varphi+H_\zeta, \qquad H_\varphi=\frac12\int d^3\mathbf x\,\varphi^T h_D\varphi.
```

Majorana 式中的 $`1/2`$ 避免对非独立的共轭自由度重复计数；Dirac 式 $`\int\Psi^\dagger h_D\Psi`$ 不再加这个 $`1/2`$。

相位变换 $`\Psi\to e^{-i\theta}\Psi`$ 对应

```math
\begin{pmatrix}\varphi\\\zeta\end{pmatrix} \longrightarrow \begin{pmatrix}\cos\theta&\sin\theta\\-\sin\theta&\cos\theta\end{pmatrix} \begin{pmatrix}\varphi\\\zeta\end{pmatrix}.
```

这解释了老师为什么把 $`Q`$ 看成两套 Majorana 场之间的旋转生成元。

### 9.3 Clifford 代数与占据数的联系

第 110—111 页将离散 Majorana 模归一化为 $`\{\chi_i,\chi_j\}=2\delta_{ij}`$。将两个 Hermitian 模合成

```math
a_j=\frac{\chi_{2j-1}+i\chi_{2j}}2, \qquad a_j^\dagger=\frac{\chi_{2j-1}-i\chi_{2j}}2,
```

便得到 $`\{a_i,a_j^\dagger\}=\delta_{ij}`$。$`N`$ 个实模式（$`N`$ 为偶数）对应 $`N/2`$ 个复费米模式，其不可约 Fock 空间维数为 $`2^{N/2}`$。这是讲义中 Clifford 代数与费米占据数讨论的计算含义。

## 10. 换成常见 gamma 教材时怎样避免符号混乱

**仅把旋量记作 **$`u,v,\bar u,\bar v`$**，并不要求把 **$`C^\mu`$** 也换掉。** 本文主公式保持课堂约定，便于直接用于现有笔记。

老师第 114—115 页给出一个酉矩阵 $`R`$（原文记为 $`s`$），使

```math
\gamma^\mu=iR^{-1}C^\mu R, \qquad \Psi_C=R\Psi_\gamma.
```

这时 $`\{\gamma^\mu,\gamma^\nu\}=-2g^{\mu\nu}`$。因此它不仅涉及换基，还包括矩阵前的 $`i`$；不能在本笔记的 slash 中直接用 $`\gamma`$ 代替 $`C`$。

若要与使用 $`\eta=\operatorname{diag}(+1,-1,-1,-1)=-g`$ 的常见教材整套对应，则明确另定义

```math
p_{\eta\mu}=\eta_{\mu\nu}p^\nu=-p_{g\mu}, \qquad \not\!p_{\mathrm{std}}=\gamma^\mu p_{\eta\mu} =-iR^{-1}\not\!p_C R.
```

于是

```math
(\not\!p_{\mathrm{std}}-m)u_{\mathrm{std}}=0, \qquad (\not\!p_{\mathrm{std}}+m)v_{\mathrm{std}}=0,
```

```math
\sum_su_{\mathrm{std},s}\bar u_{\mathrm{std},s} =\not\!p_{\mathrm{std}}+m, \qquad \sum_sv_{\mathrm{std},s}\bar v_{\mathrm{std},s} =\not\!p_{\mathrm{std}}-m.
```

这就是熟悉的教材形式。它与本文 $`m-i\not\!p_C`$、$`-m-i\not\!p_C`$ 完全对应；本文正文并未改用 $`+---`$。

## 附录 A：第 118 页的表示、相位相关恒等式

以下使用老师给定的静止自旋基及相位，并非任意重定义 $`u_s,v_s`$ 后都原样成立。这里 $`s=\pm1`$：

```math
u_s(-\mathbf p)=\beta u_s(\mathbf p),\qquad v_s(-\mathbf p)=-\beta v_s(\mathbf p).
```

定义 $`C_5=C^0C^1C^2C^3`$，则

```math
C_5^2=-1,\qquad \{C_5,C^\mu\}=0,\qquad [C_5,S^{\mu\nu}]=0.
```

```math
C_5u_s=-is\,v_{-s},\qquad C_5v_s=+is\,u_{-s},
```

```math
v_{-s}(-\mathbf p)=-sC^1C^2C^3u_s(\mathbf p),\qquad u_{-s}(-\mathbf p)=-sC^1C^2C^3v_s(\mathbf p).
```

静止时 $`S_3u_s(0)=s u_s(0)/2`$，而 $`S_3v_s(0)=-s v_s(0)/2`$。这里 $`v_s`$ 的下标沿用与 $`u_s^*`$ 配对的标签；**不能直接把 **$`v_s`$** 作为普通列向量的 **$`S_3`$** 本征值，等同于 **$`d_s^\dagger|0\rangle`$** 的物理自旋标签**。量子态的自旋由场变换和产生算符共同确定。

## 附录 B：原 PDF 页码索引

| PDF 页码 | 原讲义内容 | 本文处理 |
| --- | --- | --- |
| 104—110 | 从协变性、局域性等约束确定 Majorana 反对易关系和归一化 | 第 2、8、9 节保留结论及逻辑定位；不重复 Bessel 分布的长推导 |
| 110—112 | Clifford 代数、Fock 空间维数、四动量生成元 | 第 2、6、9 节 |
| 112—113 | Majorana 模展开、在壳旋量 | 第 3、4、9 节 |
| 114—115 | $`C^\mu`$ 与 $`\gamma^\mu`$ 换基，两个 Majorana 场合成 Dirac 场 | 第 9—10 节 |
| 116—117 | 静止旋量和 boost 后的显式解 | 第 4.3 节 |
| 118 | 旋量恒等式与 $`C_5`$ | 第 4—5 节及附录 A |
| 119 | Gordon 恒等式、自旋和、算符投影与 CAR | 第 3、5 节 |
| 120 | 能量、真空及 Pauli 原理 | 第 6、9 节 |
| 121—123 | Dirac 场构造、模展开及两套算符 | 第 2—3、9 节 |
| 124—125 | Dirac 四动量、守恒荷、粒子与反粒子 | 第 6 节 |

## 最后用于计算的最短核对清单

1. 先确认是 $`C`$-slash 还是常见教材的 gamma-slash，再使用在壳方程。

2. 普通归一化是 $`u^\dagger u=v^\dagger v=2E`$；Dirac 双线性是 $`\bar uu=2m`$、$`\bar vv=-2m`$。

3. 同动量有 $`\bar uv=0`$；等时投影要用 $`u^\dagger(\mathbf p)v(-\mathbf p)=0`$。

4. 自旋求和用外积：$`\sum u\bar u=m-i\not\!p`$，$`\sum v\bar v=-m-i\not\!p`$。

5. $`\Psi`$ 中是 $`bu+d^\dagger v`$；$`\bar\Psi`$ 中是 $`b^\dagger\bar u+d\bar v`$。

6. 能量中粒子、反粒子贡献相加，数荷中相减。

7. $`v=u^*`$ 是老师的表示和相位选择，不是任意表示下的定义。
