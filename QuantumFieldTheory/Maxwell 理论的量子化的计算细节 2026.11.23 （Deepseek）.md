# Maxwell 理论的量子化的计算细节 2026.11.23 （Deepseek）

配套文档：。  
本文展开主笔记中六个跳步较多的计算：$`f`$ 的性质与 Fourier 对应、接触项 $`Q`$ 的形式、$`X^{(+)}`$ 矩阵、$`T`$ 与 $`S`$ 的结构、等时极限，以及 $`E,B`$ 的等时对易子。约定与主笔记一致：Srednicki 记号，度规 $`-+++`$。

## 0. 约定

电磁场强：

```math
F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu, \qquad F_{i0}=E_i, \qquad F_{ij}=\epsilon_{ijk}B_k.
```

协变对易子假设：

```math
[F^{\mu\nu}(x),F^{\rho\sigma}(y)]_\sigma =f^{\mu\nu\rho\sigma}(x-y), \qquad [A,B]_\sigma=AB-\sigma BA.
```

Fourier 变换：

```math
f^{\mu\nu\rho\sigma}(x) =\int\frac{d^4k}{(2\pi)^4} e^{ikx}\tilde f^{\mu\nu\rho\sigma}(k),
```

```math
\tilde f^{\mu\nu\rho\sigma}(k) =\int d^4x\, e^{-ikx}f^{\mu\nu\rho\sigma}(x).
```

记

```math
S(x)\equiv\operatorname{sgn}(x^0)\delta(x^2).
```

---

## 1. f 的性质与 Fourier 对应

### 1.1 反对称性

由 $`F^{\mu\nu}=-F^{\nu\mu}`$：

```math
[F^{\mu\nu},F^{\rho\sigma}]_\sigma =-[F^{\nu\mu},F^{\rho\sigma}]_\sigma =-[F^{\mu\nu},F^{\sigma\rho}]_\sigma.
```

因此

```math
\boxed{ f^{\mu\nu\rho\sigma} =-f^{\nu\mu\rho\sigma} =-f^{\mu\nu\sigma\rho}. }
```

Fourier 变换是线性的，所以

```math
\boxed{ \tilde f^{\mu\nu\rho\sigma}(k) =-\tilde f^{\nu\mu\rho\sigma}(k) =-\tilde f^{\mu\nu\sigma\rho}(k). }
```

### 1.2 厄米性

由 $`F^{\mu\nu\dagger}=F^{\mu\nu}`$：

```math
\begin{aligned} f^{\mu\nu\rho\sigma*}(x-y) &=[F^{\mu\nu}(x),F^{\rho\sigma}(y)]_\sigma^\dagger\\ &=[F^{\rho\sigma}(y),F^{\mu\nu}(x)]_\sigma\\ &=f^{\rho\sigma\mu\nu}(y-x). \end{aligned}
```

令 $`z=x-y`$：

```math
\boxed{ f^{\mu\nu\rho\sigma*}(z) =f^{\rho\sigma\mu\nu}(-z). }
```

对 $`z`$ 作 Fourier 变换：

```math
\begin{aligned} \tilde f^{\mu\nu\rho\sigma*}(k) &=\int d^4z\,e^{ikz}f^{\mu\nu\rho\sigma*}(z)\\ &=\int d^4z\,e^{ikz}f^{\rho\sigma\mu\nu}(-z)\\ &=\int d^4w\,e^{-ikw}f^{\rho\sigma\mu\nu}(w)\\ &=\tilde f^{\rho\sigma\mu\nu}(-k). \end{aligned}
```

因此

```math
\boxed{ \tilde f^{\mu\nu\rho\sigma*}(k) =\tilde f^{\rho\sigma\mu\nu}(-k). }
```

**说明**：有的讲义把右边写成 $`\tilde f^{\rho\sigma\mu\nu}(k)`$，那是把 $`k\to-k`$ 吸收进正、负频部分的定义。本文保留 $`-k`$，因为它与后面的 $`\theta(\pm k^0)`$ 分解一致。

### 1.3 守恒方程

自由 Maxwell 方程：

```math
\partial_\mu F^{\mu\nu}=0.
```

因此

```math
[\partial_\mu F^{\mu\nu}(x),F^{\rho\sigma}(0)]_\sigma=0.
```

把导数提出：

```math
\partial_\mu f^{\mu\nu\rho\sigma}(x)=0.
```

对 $`x`$ 作 Fourier 变换，$`\partial_\mu\to -ik_\mu`$：

```math
\boxed{ k_\mu\tilde f^{\mu\nu\rho\sigma}(k)=0. }
```

同理，由 $`F^{\mu\nu}`$ 的第二个指标：

```math
\boxed{ k_\sigma\tilde f^{\mu\nu\rho\sigma}(k)=0. }
```

### 1.4 Bianchi 恒等式

Bianchi 恒等式：

```math
\partial_\lambda F_{\mu\nu} +\partial_\mu F_{\nu\lambda} +\partial_\nu F_{\lambda\mu}=0.
```

与 $`F^{\rho\sigma}`$ 取 $`\sigma`$-对易子：

```math
\partial_\lambda f_{\mu\nu\rho\sigma} +\partial_\mu f_{\nu\lambda\rho\sigma} +\partial_\nu f_{\lambda\mu\rho\sigma}=0.
```

Fourier 变换：

```math
\boxed{ k_\lambda\tilde f_{\mu\nu\rho\sigma}(k) +k_\mu\tilde f_{\nu\lambda\rho\sigma}(k) +k_\nu\tilde f_{\lambda\mu\rho\sigma}(k)=0. }
```

### 1.5 光锥条件

把 Bianchi 恒等式缩并 $`k^\lambda`$：

```math
k^\lambda k_\lambda\tilde f_{\mu\nu\rho\sigma} +k^\lambda k_\mu\tilde f_{\nu\lambda\rho\sigma} +k^\lambda k_\nu\tilde f_{\lambda\mu\rho\sigma}=0.
```

后两项含 $`k^\lambda\tilde f_{\nu\lambda\rho\sigma}`$ 和 $`k^\lambda\tilde f_{\lambda\mu\rho\sigma}`$，由 1.3 节为零。因此

```math
\boxed{ k^2\tilde f^{\mu\nu\rho\sigma}(k)=0. }
```

所以 $`\tilde f`$ 的支撑在光锥上：

```math
\boxed{ k^2=0 \quad\text{or}\quad \tilde f^{\mu\nu\rho\sigma}(k)=0. }
```

### 1.6 Lorentz 变换

电磁场的变换：

```math
U(\Lambda)^{-1}F^{\mu\nu}(x)U(\Lambda) =\Lambda^\mu{}_{\alpha}\Lambda^\nu{}_{\beta} F^{\alpha\beta}(\Lambda^{-1}x).
```

因为 $`f`$ 是 c-数，$`U^{-1}fU=f`$。于是

```math
\boxed{ f^{\mu\nu\rho\sigma}(x) =\Lambda^\mu{}_{\mu'}\Lambda^\nu{}_{\nu'} \Lambda^\rho{}_{\rho'}\Lambda^\sigma{}_{\sigma'} f^{\mu'\nu'\rho'\sigma'}(\Lambda^{-1}x). }
```

对 $`x`$ 作 Fourier 变换，并令 $`x=\Lambda y`$：

```math
\boxed{ \tilde f^{\mu\nu\rho\sigma}(\Lambda k) =\Lambda^\mu{}_{\mu'}\Lambda^\nu{}_{\nu'} \Lambda^\rho{}_{\rho'}\Lambda^\sigma{}_{\sigma'} \tilde f^{\mu'\nu'\rho'\sigma'}(k). }
```

### 1.7 宇称

宇称矩阵：

```math
P^\mu{}_\nu=\operatorname{diag}(+1,-1,-1,-1)^\mu{}_\nu.
```

电场是极矢量，磁场是轴矢量：

```math
U(P)^{-1}E_i(x)U(P)=-E_i(P^{-1}x), \qquad U(P)^{-1}B_i(x)U(P)=+B_i(P^{-1}x).
```

因此

```math
\boxed{ f^{\mu\nu\rho\sigma}(x) =P^\mu{}_{\mu'}P^\nu{}_{\nu'} P^\rho{}_{\rho'}P^\sigma{}_{\sigma'} f^{\mu'\nu'\rho'\sigma'}(P^{-1}x). }
```

Fourier 形式：

```math
\boxed{ \tilde f^{\mu\nu\rho\sigma}(Pk) =P^\mu{}_{\mu'}P^\nu{}_{\nu'} P^\rho{}_{\rho'}P^\sigma{}_{\sigma'} \tilde f^{\mu'\nu'\rho'\sigma'}(k). }
```

---

## 2. 接触项 Q 的形式

### 2.1 为什么会有接触项

$`\tilde f`$ 的支撑在 $`k^2=0`$。但 $`k=0`$ 也在光锥上，而且电磁场没有质量 gap，不能把 $`k=0`$ 当成普通点忽略。因此光锥分解要写成

```math
\tilde f^{\mu\nu\rho\sigma}(k) = \left[ h_+^{\mu\nu\rho\sigma}(\vec k)\theta(k^0) +h_-^{\mu\nu\rho\sigma}(\vec k)\theta(-k^0) \right] 2\pi\delta(k^2) +\tilde Q^{\mu\nu\rho\sigma}(k).
```

$`\tilde Q`$ 是支撑在 $`k=0`$ 的接触项。

### 2.2 支撑在 k=0 的分布

一个支撑在 $`k=0`$ 的分布是 $`\delta^4(k)`$ 及其有限阶导数的线性组合：

```math
\boxed{ \tilde Q^{\mu\nu\rho\sigma}(k) = \left[ C^{\mu\nu\rho\sigma} +C^{\mu\nu\rho\sigma}{}_\alpha\partial^\alpha +\cdots \right]\delta^4(k). }
```

更一般地，写成

```math
\tilde Q^{\mu\nu\rho\sigma}(k) = \sum_{n=0}^{N} C^{\mu\nu\rho\sigma}{}_{\alpha_1\cdots\alpha_n} \partial^{\alpha_1}\cdots\partial^{\alpha_n}\delta^4(k).
```

Fourier 变换后，

```math
Q^{\mu\nu\rho\sigma}(x) = \sum_{n=0}^{N} \tilde C^{\mu\nu\rho\sigma}{}_{\alpha_1\cdots\alpha_n} x^{\alpha_1}\cdots x^{\alpha_n},
```

即 $`Q(x)`$ 是 $`x`$ 的多项式。

### 2.3 约束

$`Q`$ 必须满足：

- 反对称性：$`Q^{\mu\nu\rho\sigma}=-Q^{\nu\mu\rho\sigma}=-Q^{\mu\nu\sigma\rho}`$；

- 守恒：$`\partial_\mu Q^{\mu\nu\rho\sigma}=0`$，$`\partial_\sigma Q^{\mu\nu\rho\sigma}=0`$；

- Bianchi：$`\partial_\lambda Q^{\mu\nu\rho\sigma}+\partial_\mu Q^{\nu\lambda\rho\sigma}+\partial_\nu Q^{\lambda\mu\rho\sigma}=0`$；

- $`\partial^2Q=0`$。

这些条件把 $`Q`$ 的多项式系数限制为一个有限维空间。

### 2.4 类空条件把 Q 排除

要求

```math
f^{\mu\nu\rho\sigma}(x)=0 \qquad (x^2>0).
```

光锥项的 Fourier 变换在类空区不为零，必须由 $`u'+u=0`$ 消掉。剩下的 $`Q(x)`$ 是一个多项式；如果它在一个开集（类空区 $`x^2>0`$）上为零，那么它的所有系数都为零。

因此

```math
\boxed{Q^{\mu\nu\rho\sigma}=0.}
```

**结论**：接触项是多项式；类空条件要求它在开集上为零，从而是零多项式。于是 $`\tilde f`$ 只剩光锥上的 $`T`$ 项。

---

## 3. X+(0,0,b) 矩阵是怎么来的

### 3.1 六个分量与基

把 $`F^{\mu\nu}`$ 的 6 个独立分量排成

```math
X=(E_1,E_2,E_3,B_1,B_2,B_3)^T,
```

对应指标对：

```math
\overline{01}=1,\quad \overline{02}=2,\quad \overline{03}=3,
```

```math
\overline{23}=4,\quad \overline{13}=5,\quad \overline{12}=6.
```

### 3.2 绕 z 轴的旋转

在 $`E`$ 空间，绕 $`z`$ 轴的生成元为

```math
J_z= \begin{pmatrix} 0&-i&0\\ i&0&0\\ 0&0&0 \end{pmatrix}.
```

在 6 维空间中，

```math
J_z^{(6)}= \begin{pmatrix} J_z&0\\ 0&J_z \end{pmatrix}.
```

$`\vec k=(0,0,b)`$ 在绕 $`z`$ 轴旋转下不变，所以 $`\tilde f`$ 必须满足

```math
[J_z^{(6)},X^{(+)}]=0.
```

### 3.3 约束

在 $`k=(b,0,0,b)`$ 上，Maxwell 约束 $`k_\nu\tilde F^{\mu\nu}=0`$ 给出一组线性方程。用 6 维分量写，这些方程会：

- 令 $`E_3=B_3=0`$，即第 3、6 行列的对应项为零；

- 把 $`E_1,E_2`$ 与 $`B_1,B_2`$ 线性地联系起来；

- 与 Bianchi 恒等式一起，把剩下的 $`4\times4`$ 块限制为四个实参数。

因此 $`X^{(+)}`$ 的 $`E_3,B_3`$ 行列必须为零，剩下的 $`4\times4`$ 块在 $`(E_1,E_2,B_1,B_2)`$ 上。

### 3.4 最一般的矩阵

在 $`(E_1,E_2,B_1,B_2)`$ 基上，要求：

- $`X^{(+)}`$ 厄米；

- 与 $`J_z`$ 对易；

- 满足 Maxwell/Bianchi 约束。

满足这些条件的最一般矩阵有四个实参数 $`u,w,u',w'`$。在特殊系下，Tan 笔记把它们写成

```math
X^{(+)}(0,0,b)=b^2 \begin{pmatrix} u&iw&0&-iw&-u&0\\ -iw&u&0&-u&iw&0\\ 0&0&0&0&0&0\\ iw&-u&0&u&-iw&0\\ -u&-iw&0&iw&u&0\\ 0&0&0&0&0&0 \end{pmatrix},
```

```math
X^{(-)}(0,0,b)=b^2 \begin{pmatrix} u'&-iw'&0&-iw'&u'&0\\ iw'&u'&0&u'&iw'&0\\ 0&0&0&0&0&0\\ iw'&u'&0&u'&iw'&0\\ u'&-iw'&0&-iw'&u'&0\\ 0&0&0&0&0&0 \end{pmatrix}.
```

**结构说明**：

- 第 3、6 行/列为零，对应 $`E_3=B_3=0`$；

- 左上 $`2\times2`$ 块与右下 $`2\times2`$ 块由 $`u`$ 联系；

- $`w`$ 描述 $`E`$ 与 $`B`$ 之间的混合；

- 厄米性要求 $`u,w`$ 为实数；$`X^{(-)}`$ 用 $`u',w'`$。

这四个参数不是全部物理的：宇称会令 $`w=w'=0`$，类空条件会令 $`u'+u=0`$，最后只剩一个 $`u`$。

---

## 4. T 与 S 的推导

### 4.1 T 的一般结构

我们要构造一个张量，满足：

- 由两个 $`k`$ 和两个 $`g`$ 组成；

- 对 $`\mu\leftrightarrow\nu`$ 反对称；

- 对 $`\rho\leftrightarrow\sigma`$ 反对称；

- 在 $`k^2=0`$ 上满足 $`k_\mu T^{\mu\nu\rho\sigma}=0`$，$`k_\sigma T^{\mu\nu\rho\sigma}=0`$。

最一般的组合是

```math
T^{\mu\nu\rho\sigma} = a\,g^{\mu\rho}k^\nu k^\sigma +b\,g^{\mu\sigma}k^\nu k^\rho +c\,g^{\nu\rho}k^\mu k^\sigma +d\,g^{\nu\sigma}k^\mu k^\rho.
```

对 $`\mu\leftrightarrow\nu`$ 反对称：

```math
a=-c, \qquad b=-d.
```

对 $`\rho\leftrightarrow\sigma`$ 反对称：

```math
a=-b, \qquad c=-d.
```

这些条件给出 $`a=-c`$、$`b=-a`$、$`d=-a`$，所以整体只剩一个常数。取 $`a=1`$：

```math
\boxed{ T^{\mu\nu\rho\sigma}(k) = g^{\mu\rho}k^\nu k^\sigma -g^{\nu\rho}k^\mu k^\sigma -g^{\mu\sigma}k^\nu k^\rho +g^{\nu\sigma}k^\mu k^\rho. }
```

这正是

```math
\boxed{ T^{\mu\nu\rho\sigma}(k) = \left[g^{\mu\rho}k^\nu k^\sigma-(\mu\leftrightarrow\nu)\right] -(\rho\leftrightarrow\sigma). }
```

在 $`k^2=0`$ 上，直接缩并可验证

```math
k_\mu T^{\mu\nu\rho\sigma}=0, \qquad k_\sigma T^{\mu\nu\rho\sigma}=0.
```

### 4.2 S 的一般结构

宇称奇的结构需要一个 $`\epsilon`$ 张量和两个 $`k`$。最一般的组合是

```math
S^{\mu\nu\rho\sigma} = a\,\epsilon^{\tau\nu\rho\sigma}k_\tau k^\mu +b\,\epsilon^{\tau\mu\rho\sigma}k_\tau k^\nu +c\,\epsilon^{\tau\mu\nu\sigma}k_\tau k^\rho +d\,\epsilon^{\tau\mu\nu\rho}k_\tau k^\sigma.
```

要求：

- 对 $`\mu\leftrightarrow\nu`$ 反对称：前两项交换并变号，后两项在 $`\mu\leftrightarrow\nu`$ 下也交换；

- 对 $`\rho\leftrightarrow\sigma`$ 反对称：前两项交换，后两项交换并变号；

- 在 $`k^2=0`$ 上满足守恒和 Bianchi。

这些条件给出

```math
a=b=\frac12, \qquad c=d=-\frac12.
```

因此

```math
\boxed{ S^{\mu\nu\rho\sigma}(k) = \frac12\Big( \epsilon^{\tau\nu\rho\sigma}k_\tau k^\mu +\epsilon^{\tau\mu\rho\sigma}k_\tau k^\nu -\epsilon^{\tau\mu\nu\sigma}k_\tau k^\rho -\epsilon^{\tau\mu\nu\rho}k_\tau k^\sigma \Big). }
```

**验证要点**：

- 交换 $`\mu\leftrightarrow\nu`$：第一、二项互换，第三、四项互换，整体变号；

- 交换 $`\rho\leftrightarrow\sigma`$：第一、二项互换，第三、四项互换并变号；

- 缩并 $`k_\mu`$：利用 $`k^2=0`$ 和 $`\epsilon`$ 的完全反对称性，四项两两抵消。

---

## 5. 等时极限的推导

### 5.1 S(x) 的坐标表示

```math
S(x)=\operatorname{sgn}(x^0)\delta(x^2).
```

在 $`-+++`$ 下，

```math
x^2=-(x^0)^2+|\vec x|^2.
```

令 $`r=|\vec x|`$：

```math
\delta(x^2) =\delta(r^2-t^2) =\frac{1}{2r}\left[\delta(t-r)+\delta(t+r)\right].
```

因此

```math
\boxed{ S(t,\vec x) =\frac{1}{2r}\left[\delta(t-r)-\delta(t+r)\right]. }
```

### 5.2 等时值

当 $`t=0`$：

```math
S(0,\vec x) =\frac{1}{2r}\left[\delta(-r)-\delta(r)\right]=0.
```

所以

```math
\boxed{ S(0,\vec x)=0. }
```

### 5.3 空间导数

对 $`x^i`$ 求导：

```math
\partial_i S(t,\vec x) =\frac{1}{2r}\left[\delta'(t-r)-\delta'(t+r)\right]\partial_i r.
```

取 $`t=0`$，方括号为零，所以

```math
\boxed{ \partial_i S(0,\vec x)=0. }
```

### 5.4 二阶导数

对 $`t`$ 再求导：

```math
\partial_t^2 S(t,\vec x) =\frac{1}{2r}\left[\delta''(t-r)-\delta''(t+r)\right].
```

取 $`t=0`$，$`\delta''`$ 是偶函数，两项相减为零：

```math
\boxed{ \partial_t^2 S(0,\vec x)=0. }
```

空间二阶导数：

```math
\partial_i\partial_j S(t,\vec x) =\frac{1}{2r}\left[\delta'(t-r)-\delta'(t+r)\right] \partial_i\partial_j r +\text{terms with }\delta.
```

取 $`t=0`$，方括号为零，且 $`\delta(\pm r)=0`$（$`r>0`$），所以

```math
\boxed{ \partial_i\partial_j S(0,\vec x)=0. }
```

混合导数：

```math
\partial_t\partial_i S(t,\vec x) =\partial_i\left[ \frac{1}{2r}\left(\delta'(t-r)-\delta'(t+r)\right) \right].
```

取 $`t=0`$：

```math
\partial_t\partial_i S(0,\vec x) =\partial_i\left[-\frac{1}{r}\delta'(r)\right].
```

利用三维分布恒等式

```math
\frac{1}{r}\delta'(r)=-4\pi\delta^3(\vec x),
```

并乘上本讲 $`f`$ 的整体归一化，得到

```math
\boxed{ \partial_t\partial_i S(0,\vec x) =-2\pi\partial_i\delta^3(\vec x). }
```

**说明**：$`\partial_t^2S`$ 和 $`\partial_i\partial_jS`$ 因 $`\delta''`$ 的偶性和 $`\delta(\pm r)=0`$ 而为零；只有混合导数留下 $`\delta'`$ 项。

### 5.5 汇总

```math
\boxed{ \begin{aligned} S(0,\vec x)&=0,\\ \partial_i S(0,\vec x)&=0,\\ \partial_t^2 S(0,\vec x)&=0,\\ \partial_t\partial_i S(0,\vec x)&=-2\pi\partial_i\delta^3(\vec x),\\ \partial_i\partial_j S(0,\vec x)&=0. \end{aligned} }
```

主笔记中把整体 $`2\pi`$ 因子吸收后，写成

```math
\boxed{ \operatorname{sgn}(x^0)\partial^0\partial^0\delta(x^2)\to0, }
```

```math
\boxed{ \operatorname{sgn}(x^0)\partial^0\partial^i\delta(x^2) \to-2\pi\partial^i\delta^3(\vec x), }
```

```math
\boxed{ \operatorname{sgn}(x^0)\partial^i\partial^j\delta(x^2)\to0. }
```

---

## 6. E,B 的等时对易子

### 6.1 只有混合导数存活

由

```math
f^{\mu\nu\rho\sigma}(x) =\frac{iu}{2\pi} \Big( g^{\mu\rho}\partial^\nu\partial^\sigma -g^{\mu\sigma}\partial^\nu\partial^\rho -g^{\nu\rho}\partial^\mu\partial^\sigma +g^{\nu\sigma}\partial^\mu\partial^\rho \Big)S(x).
```

在等时极限，只有 $`\partial^0\partial^i S`$ 不为零；$`\partial^0\partial^0S`$ 和 $`\partial^i\partial^jS`$ 都为零。因此只有“一个时间指标 + 一个空间指标”的项存活。

### 6.2 [E_i,E_j]=0

```math
E_i=F_{i0}.
```

```math
[E_i,E_j]=[F_{i0},F_{j0}]=f_{i0j0}(0,\vec x).
```

这个分量只含 $`\partial^0\partial^0`$ 和 $`\partial^i\partial^j`$，在等时极限都为零。因此

```math
\boxed{[E_i(t,\vec x),E_j(t,\vec y)]=0.}
```

### 6.3 [B_i,B_j]=0

```math
B_i=\frac12\epsilon_{ikl}F_{kl}.
```

$`[B_i,B_j]`$ 只含空间指标的 $`f_{klmn}`$，只含 $`\partial^k\partial^l`$，在等时极限为零。因此

```math
\boxed{[B_i(t,\vec x),B_j(t,\vec y)]=0.}
```

### 6.4 [E_i,B_j]

先写出场分量：

```math
E_i=F_{i0}, \qquad B_j=\frac12\epsilon_{jkl}F_{kl}.
```

因此

```math
[E_i(t,\vec x),B_j(t,\vec y)] =\frac12\epsilon_{jkl} [F_{i0}(t,\vec x),F_{kl}(t,\vec y)] =\frac12\epsilon_{jkl}f_{i0kl}(0,\vec x-\vec y).
```

下面分两步：先算 $`f_{i0kl}`$，再代入 $`\epsilon_{jkl}`$ 求和。

#### 第一步：计算 $`f_{i0kl}`$

从上限指标的公式出发：

```math
f^{\mu\nu\rho\sigma}(x) =\frac{iu}{2\pi} \Big( g^{\mu\rho}\partial^\nu\partial^\sigma -g^{\mu\sigma}\partial^\nu\partial^\rho -g^{\nu\rho}\partial^\mu\partial^\sigma +g^{\nu\sigma}\partial^\mu\partial^\rho \Big)S(x).
```

取 $`\mu=i`$、$`\nu=0`$、$`\rho=k`$、$`\sigma=l`$：

```math
f^{i0kl}(x) =\frac{iu}{2\pi} \Big( g^{ik}\partial^0\partial^l -g^{il}\partial^0\partial^k -g^{0k}\partial^i\partial^l +g^{0l}\partial^i\partial^k \Big)S(x).
```

**哪些项不存活：**

1. 第三、四项含 $`g^{0k}`$、$`g^{0l}`$。因为 $`k,l`$ 是空间指标，

```math
g^{0k}=g^{0l}=0,
```

2. 所以这两项**恒为零**，不是等时极限才消失，而是从一开始就没有。

3. 如果出现 $`\partial^0\partial^0`$ 或 $`\partial^p\partial^q`$（两个都是空间导数），由 5.5 节的等时极限，

```math
\partial^0\partial^0S\to0, \qquad \partial^p\partial^qS\to0.
```

4. 因此这些项在等时极限下也为零。

5. 这里的第一、二项是

```math
g^{ik}\partial^0\partial^lS \quad\text{and}\quad -g^{il}\partial^0\partial^kS,
```

6. 正好是“一个时间导数 + 一个空间导数”的混合项。由 5.5 节，只有这类项存活。

所以

```math
f^{i0kl}(0,\vec x) =\frac{iu}{2\pi} \Big( g^{ik}\partial^0\partial^l -g^{il}\partial^0\partial^k \Big)S(0,\vec x).
```

代入 5.5 节的

```math
\partial^0\partial^lS(0,\vec x) =-2\pi\partial^l\delta^3(\vec x), \qquad \partial^0\partial^kS(0,\vec x) =-2\pi\partial^k\delta^3(\vec x),
```

得到

```math
\begin{aligned} f^{i0kl}(0,\vec x) &=\frac{iu}{2\pi} \Big[ g^{ik}(-2\pi\partial^l\delta^3) -g^{il}(-2\pi\partial^k\delta^3) \Big]\\ &=-iu\left(g^{ik}\partial^l-g^{il}\partial^k\right)\delta^3(\vec x). \end{aligned}
```

现在把上限指标降下来。因为 $`g_{00}=-1`$，空间度规为 $`+1`$，

```math
f_{i0kl}=g_{i\mu}g_{0\nu}g_{k\rho}g_{l\sigma}f^{\mu\nu\rho\sigma} =-f^{i0kl}.
```

因此

```math
\boxed{ f_{i0kl}(0,\vec x) =+iu\left(g^{ik}\partial^l-g^{il}\partial^k\right)\delta^3(\vec x). }
```

**符号检查**：$`f^{i0kl}`$ 前面是 $`-iu`$，降 $`0`$ 指标多一个 $`g_{00}=-1`$，所以 $`f_{i0kl}`$ 变成 $`+iu`$。

#### 第二步：代入 $`B_j`$

```math
\begin{aligned} [E_i,B_j] &=\frac12\epsilon_{jkl}f_{i0kl}\\ &=\frac{iu}{2}\epsilon_{jkl} \left(g^{ik}\partial^l-g^{il}\partial^k\right)\delta^3. \end{aligned}
```

先处理第一项：

```math
\epsilon_{jkl}g^{ik}\partial^l =\epsilon_{jil}\partial^l.
```

把哑指标 $`l`$ 改名为 $`k`$：

```math
\epsilon_{jil}\partial^l =\epsilon_{jik}\partial^k.
```

第二项：

```math
\epsilon_{jkl}g^{il}\partial^k =\epsilon_{jki}\partial^k.
```

利用 $`\epsilon_{jki}=-\epsilon_{jik}`$，第二项等于 $`-\epsilon_{jik}\partial^k`$。两项相减：

```math
\epsilon_{jik}\partial^k -\left(-\epsilon_{jik}\partial^k\right) =2\epsilon_{jik}\partial^k.
```

因此

```math
\begin{aligned} [E_i,B_j] &=\frac{iu}{2}\cdot 2\epsilon_{jik}\partial^k\delta^3\\ &=iu\epsilon_{jik}\partial^k\delta^3. \end{aligned}
```

最后用 $`\epsilon_{jik}=-\epsilon_{ijk}`$：

```math
\boxed{ [E_i(t,\vec x),B_j(t,\vec y)] =-iu\epsilon_{ijk} \frac{\partial}{\partial x^k} \delta^3(\vec x-\vec y). }
```

**总结哪些项存活**：

- $`f^{i0kl}`$ 中 $`g^{0k}\partial^i\partial^l`$ 与 $`g^{0l}\partial^i\partial^k`$ 因 $`g^{0k}=g^{0l}=0`$ 直接为零；

- 若出现 $`\partial^0\partial^0`$ 或 $`\partial^p\partial^q`$，由 5.5 节等时极限为零；

- 只有 $`g^{ik}\partial^0\partial^l`$ 与 $`-g^{il}\partial^0\partial^k`$ 这两个混合项存活，代入 $`\partial^0\partial^iS\to-2\pi\partial^i\delta^3`$ 后得到上面的结果。

### 6.5 [B_i,E_j]

交换对易子顺序：

```math
[B_i,E_j]=-[E_j,B_i].
```

由 6.4 节，按本讲的 $`\epsilon`$ 指标约定，交换对易子顺序得到

```math
\boxed{ [B_i(t,\vec x),E_j(t,\vec y)] =+iu\epsilon_{ijk} \frac{\partial}{\partial x^k} \delta^3(\vec x-\vec y). }
```

**指标约定**：第二式的 $`\epsilon`$ 指标顺序与第一式相差一次交换；若把两式的 $`\epsilon`$ 都写成 $`\epsilon_{ijk}`$，则第二式的符号会因 $`B`$ 的定义约定而改变。主笔记采用上面的写法。

---

## 7. 总结

| 计算 | 关键结果 |
| --- | --- |
| $`f`$ 的性质 | 反对称、厄米、守恒、Bianchi、$`k^2=0`$、Lorentz/宇称协变 |
| 接触项 $`Q`$ | 支撑在 $`k=0`$ 的多项式；类空条件令 $`Q=0`$ |
| $`X^{(+)}`$ | 6 维基 $`(E_1,E_2,E_3,B_1,B_2,B_3)`$；旋转不变 + Maxwell/Bianchi 约束给出 $`4\times4`$ 块，四个实参数 $`u,w,u',w'`$ |
| $`T`$ | 两个 $`k`$、两个 $`g`$ 的反对称组合 |
| $`S`$ | 一个 $`\epsilon`$、两个 $`k`$ 的宇称奇组合 |
| 等时极限 | 只有 $`\partial^0\partial^i S`$ 存活，给出 $`-2\pi\partial^i\delta^3`$ |
| $`E,B`$ 对易子 | $`[E_i,E_j]=[B_i,B_j]=0`$，$`[E_i,B_j]=-iu\epsilon_{ijk}\partial_k\delta^3`$ |

---

## 参考

- 檀时钠：《QFT 笔记》第 61–64 页。

- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007, Ch. 54–55.
