# Majorana 理论的量子化的计算细节 2026.11.16（Deepseek）

配套文档：。  
本文只展开主笔记中四个跳步较多的计算：2.3 的洛伦兹协变性、6.1 的 $`I_2`$ 等时极限、7.2 的 Hamiltonian 对易子、7.3 的动量对易子。约定与主笔记完全一致：Srednicki 记号，度规 $`-+++`$。

## 0. 约定与常用恒等式

度规与四维动量：

```math
\eta_{\mu\nu}=\operatorname{diag}(-1,+1,+1,+1), \qquad k^\mu=(\omega,\mathbf{k}), \qquad k_\mu=(-\omega,\mathbf{k}),
```

```math
k\cdot x=-\omega t+\mathbf{k}\cdot\mathbf{x}, \qquad k^2=-\omega^2+\mathbf{k}^2.
```

Majorana 场满足

```math
(C^\mu\partial_\mu+m)\phi=0, \qquad \frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}I.
```

本讲采用的实表示中，$`C^0`$ 反对称，$`C^i`$ 对称：

```math
(C^0)^T=-C^0, \qquad (C^i)^T=C^i.
```

由此可得两个反复使用的矩阵性质：

```math
\boxed{(C^0C^i)^T=C^0C^i,} \qquad \boxed{(C^0)^T=-C^0.}
```

**证明**：

```math
(C^0C^i)^T=(C^i)^T(C^0)^T=C^i(-C^0)=-C^iC^0.
```

由 Clifford 代数，$`C^0C^i=-C^iC^0`$，所以

```math
-C^iC^0=C^0C^i.
```

即 $`C^0C^i`$ 对称。

等时反对易关系：

```math
\boxed{ \{\phi_a(t,\mathbf{x}),\phi_b(t,\mathbf{y})\} =\delta_{ab}\delta^3(\mathbf{x}-\mathbf{y}). }
```

本文反复使用费米子双线性恒等式：

```math
\boxed{[AB,C]=A\{B,C\}-\{A,C\}B.}
```

**证明**：

```math
\begin{aligned} A\{B,C\}-\{A,C\}B &=A(BC+CB)-(AC+CA)B\\ &=ABC+ACB-ACB-CAB\\ &=ABC-CAB\\ &=[AB,C]. \end{aligned}
```

以及 $`\delta`$ 函数的分部积分：

```math
\boxed{ \int d^3y\,f(\mathbf{y})\frac{\partial}{\partial y^i}\delta^3(\mathbf{y}-\mathbf{x}) =-\frac{\partial f(\mathbf{x})}{\partial x^i}. }
```

---

## 1. 主笔记 2.3：洛伦兹协变性

### 1.1 f 是 c-数

由定义

```math
[\phi_a(x),\phi_b(y)]_\sigma=f_{ab}(x-y).
```

右边是 c-数矩阵，不是算符。因此对任意 Lorentz 变换 $`U(\Lambda)`$，

```math
\boxed{U(\Lambda)^{-1}f_{ab}(x-y)U(\Lambda)=f_{ab}(x-y).}
```

**理由**：$`f_{ab}`$ 是单位算符的倍数，$`U^{-1}IU=I`$。

### 1.2 把变换作用到 σ-对易子上

场算符的变换为

```math
U(\Lambda)^{-1}\phi_a(x)U(\Lambda) =L_{ac}(\Lambda)\phi_c(\Lambda^{-1}x).
```

对 $`\sigma`$-对易子整体作变换：

```math
\begin{aligned} U^{-1}[\phi_a(x),\phi_b(y)]_\sigma U &=[U^{-1}\phi_a(x)U,U^{-1}\phi_b(y)U]_\sigma\\ &=[L_{ac}\phi_c(\Lambda^{-1}x),L_{bd}\phi_d(\Lambda^{-1}y)]_\sigma. \end{aligned}
```

**理由**：$`U^{-1}(AB-\sigma BA)U=(U^{-1}AU)(U^{-1}BU)-\sigma(U^{-1}BU)(U^{-1}AU)`$，所以 $`\sigma`$-对易子的结构在幺正变换下保持不变。

$`L_{ac},L_{bd}`$ 是 c-数，可以提出 $`\sigma`$-对易子：

```math
\begin{aligned} [L_{ac}\phi_c(x'),L_{bd}\phi_d(y')]_\sigma &=L_{ac}L_{bd}[\phi_c(x'),\phi_d(y')]_\sigma\\ &=L_{ac}L_{bd}f_{cd}(x'-y'), \end{aligned}
```

其中

```math
x'=\Lambda^{-1}x, \qquad y'=\Lambda^{-1}y.
```

于是

```math
f_{ab}(x-y) =L_{ac}(\Lambda)L_{bd}(\Lambda) f_{cd}\left(\Lambda^{-1}(x-y)\right).
```

### 1.3 矩阵形式

令

```math
z=x-y.
```

则

```math
f_{ab}(z) =L_{ac}(\Lambda)L_{bd}(\Lambda)f_{cd}(\Lambda^{-1}z).
```

因为 $`(L^T)_{db}=L_{bd}`$，可以写成矩阵乘法：

```math
\boxed{ f(z)=L(\Lambda)f(\Lambda^{-1}z)L(\Lambda)^T. }
```

**指标检查**：

```math
(LfL^T)_{ab}=L_{ac}f_{cd}(L^T)_{db}=L_{ac}f_{cd}L_{bd}.
```

与上式一致。

令 $`z=\Lambda w`$，即 $`w=\Lambda^{-1}z`$，得到等价的协变形式：

```math
\boxed{ f(\Lambda w)=L(\Lambda)f(w)L(\Lambda)^T. }
```

### 1.4 Fourier 变换

定义

```math
\tilde f(k)=\int d^4z\,f(z)e^{-ikz}.
```

计算 $`\tilde f(\Lambda k)`$：

```math
\tilde f(\Lambda k) =\int d^4z\,f(z)e^{-i(\Lambda k)\cdot z}.
```

令

```math
z=\Lambda w.
```

因为 $`\Lambda`$ 是正时洛伦兹变换，

```math
|\det\Lambda|=1, \qquad d^4z=d^4w.
```

并且

```math
(\Lambda k)\cdot(\Lambda w)=k\cdot w,
```

因为 $`\Lambda^T\eta\Lambda=\eta`$。于是

```math
\begin{aligned} \tilde f(\Lambda k) &=\int d^4w\,f(\Lambda w)e^{-ik\cdot w}\\ &=\int d^4w\,L f(w)L^T e^{-ik\cdot w}\\ &=L\left(\int d^4w\,f(w)e^{-ik\cdot w}\right)L^T\\ &=L\tilde f(k)L^T. \end{aligned}
```

因此

```math
\boxed{ \tilde f(\Lambda k)=L(\Lambda)\tilde f(k)L(\Lambda)^T. }
```

**化简理由**：$`L`$ 与 $`w`$ 无关，可以提出积分；$`|\det\Lambda|=1`$ 保证测度不变；$`(\Lambda k)\cdot(\Lambda w)=k\cdot w`$ 保证指数上的动量也“跟着变换回去”。

---

## 2. 主笔记 6.1：I2 的等时极限

### 2.1 动量积分表示

$`I(x)`$ 的 Bessel 表达式等价于下面的动量积分：

```math
I(t,\mathbf{x}) =\int\frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf{p}}} e^{-i\omega_{\mathbf{p}}t+i\mathbf{p}\cdot\mathbf{x}}, \qquad \omega_{\mathbf{p}}=\sqrt{\mathbf{p}^2+m^2}.
```

定义

```math
I_2(x)=-\operatorname{Im}I(x).
```

### 2.2 等时值 I2(0,x)=0

取 $`t=0`$：

```math
I(0,\mathbf{x}) =\int\frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf{p}}} e^{i\mathbf{p}\cdot\mathbf{x}}.
```

首先，它是实数：

```math
I^*(0,\mathbf{x}) =\int\frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf{p}}} e^{-i\mathbf{p}\cdot\mathbf{x}} =I(0,\mathbf{x}),
```

最后一步把积分变量 $`\mathbf{p}\to-\mathbf{p}`$。其次，它只依赖于 $`|\mathbf{x}|`$（旋转不变）。

因此

```math
I(0,\mathbf{x})=F(|\mathbf{x}|)\in\mathbb{R}.
```

所以

```math
\boxed{I_2(0,\mathbf{x})=-\operatorname{Im}I(0,\mathbf{x})=0.}
```

**说明**：$`x=0`$ 处 $`I(0,\mathbf{0})`$ 本身发散，但发散部分是实的，虚部仍为零；作为分布，$`I_2(0,\mathbf{x})=0`$。

### 2.3 空间导数

因为 $`I(0,\mathbf{x})=F(|\mathbf{x}|)`$ 是实函数，它的空间梯度也是实的：

```math
\partial_i I(0,\mathbf{x}) =\partial_i F(|\mathbf{x}|)\in\mathbb{R}.
```

因此

```math
\boxed{ \partial_i I_2(0,\mathbf{x}) =-\operatorname{Im}\partial_i I(0,\mathbf{x})=0. }
```

**说明**：在 $`x=0`$ 处，$`F(|\mathbf{x}|)`$ 只依赖于 $`r=|\mathbf{x}|`$，其梯度正比于 $`\mathbf{x}`$，作为分布是奇函数，积分为零；不会出现 $`\delta^3(\mathbf{x})`$。

### 2.4 时间导数

对 $`t`$ 求导：

```math
\partial_t I(t,\mathbf{x}) =\int\frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf{p}}} (-i\omega_{\mathbf{p}}) e^{-i\omega_{\mathbf{p}}t+i\mathbf{p}\cdot\mathbf{x}}.
```

取 $`t=0`$，$`\omega_{\mathbf{p}}`$ 与分母抵消：

```math
\begin{aligned} \partial_t I(0,\mathbf{x}) &=-\frac{i}{2} \int\frac{d^3p}{(2\pi)^3} e^{i\mathbf{p}\cdot\mathbf{x}}\\ &=-\frac{i}{2}\delta^3(\mathbf{x}). \end{aligned}
```

因此

```math
\begin{aligned} \partial_t I_2(0,\mathbf{x}) &=-\operatorname{Im}\partial_t I(0,\mathbf{x})\\ &=-\operatorname{Im}\left(-\frac{i}{2}\delta^3(\mathbf{x})\right)\\ &=+\frac12\delta^3(\mathbf{x}). \end{aligned}
```

**符号检查**：$`-i/2`$ 的虚部是 $`-1/2`$；外面再乘一个负号，得到 $`+1/2`$。

总结：

```math
\boxed{ I_2(0,\mathbf{x})=0, \qquad \partial_i I_2(0,\mathbf{x})=0, \qquad \partial_t I_2(0,\mathbf{x}) =\frac12\delta^3(\mathbf{x}). }
```

这正是主笔记 6.2 中计算等时反对易子时用到的三个极限。

**与 Bessel 表达式的关系**：这里的动量积分与主笔记中的 $`K_1`$ 表达式等价。$`i\varepsilon`$ 规定保证光锥上的奇点有定义；等时极限先取 $`t=0`$，再取 $`\varepsilon\to0^+`$。实部的发散不影响虚部，所以 $`I_2(0,\mathbf{x})=0`$，而时间导数留下 $`\delta^3(\mathbf{x})`$。

---

## 3. 主笔记 7.2：Hamiltonian 对易子的完整推导

### 3.1 设置

等时反对易关系：

```math
\{\phi_a(t,\mathbf{y}),\phi_b(t,\mathbf{x})\} =\delta_{ab}\delta^3(\mathbf{y}-\mathbf{x}).
```

猜测 Hamiltonian 为

```math
H=\eta\int d^3y\, \phi_a(y)\left(S_{ab}\partial_i^y+mC^0_{ab}\right)\phi_b(y),
```

其中

```math
S_{ab}\equiv(C^0C^i)_{ab}.
```

注意 $`\partial_i^y`$ 只作用在第二个场 $`\phi_b(y)`$ 上。

记

```math
M_{ab}\equiv S_{ab}\partial_i^y+mC^0_{ab}.
```

### 3.2 费米子双线性对易子

对任意矩阵 $`M`$，

```math
\begin{aligned} [\phi_a M_{ab}\phi_b,\phi_c] &=\phi_a M_{ab}\{\phi_b,\phi_c\} -\{\phi_a,\phi_c\}M_{ab}\phi_b. \end{aligned}
```

**理由**：用 $`[AB,C]=A\{B,C\}-\{A,C\}B`$，其中 $`A=\phi_a`$，$`B=M_{ab}\phi_b`$。

等时代入

```math
\{\phi_b(y),\phi_c(x)\}=\delta_{bc}\delta^3(y-x), \qquad \{\phi_a(y),\phi_c(x)\}=\delta_{ac}\delta^3(y-x).
```

得到

```math
[\phi_a M_{ab}\phi_b,\phi_c] =\delta^3(y-x)\left(\phi_a M_{ac}-M_{ca}\phi_a\right).
```

**指标检查**：第一项 $`\phi_a M_{ab}\delta_{bc}=\phi_a M_{ac}`$；第二项 $`\delta_{ac}M_{ab}\phi_b=M_{cb}\phi_b`$，把 $`b`$ 改名为 $`a`$ 得 $`M_{ca}\phi_a`$。

### 3.3 质量项

质量项对应 $`M_{ab}=mC^0_{ab}`$，没有导数。代入上式：

```math
\begin{aligned} [\phi_a mC^0_{ab}\phi_b,\phi_c] &=m\delta^3(y-x)\left(\phi_a C^0_{ac}-C^0_{ca}\phi_a\right). \end{aligned}
```

因为 $`C^0`$ 反对称，

```math
C^0_{ca}=-C^0_{ac}.
```

所以

```math
\phi_a C^0_{ac}-C^0_{ca}\phi_a =\phi_a C^0_{ac}+C^0_{ac}\phi_a =\{ \phi_a,C^0_{ac}\}.
```

$`C^0_{ac}`$ 是 c-数，可以与 $`\phi_a`$ 交换。于是

```math
\{\phi_a,C^0_{ac}\}=2C^0_{ac}\phi_a.
```

因此

```math
\boxed{ [\phi_a mC^0_{ab}\phi_b,\phi_c] =2mC^0_{ac}\phi_a\delta^3(y-x). }
```

### 3.4 导数项：导数作用在 δ 上

导数项对应 $`M_{ab}=S_{ab}\partial_i^y`$。这里最容易出错：$`\partial_i^y`$ 作用在 $`\phi_b(y)`$ 上，但在对易子中它会作用到 $`\delta`$ 函数上。

```math
\begin{aligned} [\phi_a S_{ab}\partial_i^y\phi_b,\phi_c] &=S_{ab}\Big( \phi_a\partial_i^y\{\phi_b,\phi_c\} -\{\phi_a,\phi_c\}\partial_i^y\phi_b \Big). \end{aligned}
```

第一项：

```math
\phi_a S_{ab}\partial_i^y\left(\delta_{bc}\delta^3(y-x)\right) =\phi_a S_{ac}\partial_i^y\delta^3(y-x).
```

对 $`y`$ 积分，分部积分：

```math
\begin{aligned} \int d^3y\,\phi_a(y)S_{ac}\partial_i^y\delta^3(y-x) &=-\int d^3y\,\left(\partial_i^y\phi_a(y)\right)S_{ac}\delta^3(y-x)\\ &=-S_{ac}\partial_i\phi_a(x). \end{aligned}
```

第二项：

```math
-\int d^3y\,\delta_{ac}\delta^3(y-x)S_{ab}\partial_i^y\phi_b(y) =-S_{cb}\partial_i\phi_b(x).
```

把第一项的哑指标 $`a`$ 改名为 $`b`$：

```math
-S_{ac}\partial_i\phi_a =-S_{bc}\partial_i\phi_b.
```

因为 $`S_{ab}=(C^0C^i)_{ab}`$ 对称，

```math
S_{bc}=S_{cb}.
```

两项相加：

```math
-S_{bc}\partial_i\phi_b-S_{cb}\partial_i\phi_b =-2S_{cb}\partial_i\phi_b.
```

因此

```math
\boxed{ [\phi_a S_{ab}\partial_i^y\phi_b,\phi_c] =-2S_{cb}\partial_i\phi_b\,\delta^3(y-x). }
```

**关键点**：如果直接把 $`S\partial_i`$ 当成普通矩阵，会漏掉“导数作用在 $`\delta`$ 上”产生的那个负号；正是这个负号让两项同号，给出因子 $`2`$。

### 3.5 合并

```math
\begin{aligned} [H,\phi_c] &=\eta\int d^3y\left( [\phi_a S_{ab}\partial_i^y\phi_b,\phi_c] +[\phi_a mC^0_{ab}\phi_b,\phi_c] \right)\\ &=\eta\int d^3y\,\delta^3(y-x) \left(-2S_{cb}\partial_i\phi_b+2mC^0_{cb}\phi_b\right)\\ &=-2\eta\left(S_{cb}\partial_i\phi_b+mC^0_{cb}\phi_b\right). \end{aligned}
```

于是

```math
i[H,\phi_c] =-2i\eta\left(S_{cb}\partial_i\phi_b+mC^0_{cb}\phi_b\right).
```

### 3.6 确定 η

时间演化方程：

```math
\partial_t\phi_c =S_{cb}\partial_i\phi_b+mC^0_{cb}\phi_b.
```

要求 Heisenberg 方程

```math
i[H,\phi_c]=\partial_t\phi_c,
```

比较系数：

```math
-2i\eta=1 \quad\Longrightarrow\quad \eta=\frac{1}{-2i}=\frac{i}{2}.
```

所以

```math
\boxed{ H=\frac{i}{2}\int d^3y\, \phi_a\left[(C^0C^i)_{ab}\partial_i\phi_b+mC^0_{ab}\phi_b\right]. }
```

等价地，

```math
\boxed{ H=\frac{i}{2}\int d^3y\, \phi^T C^0(C^i\partial_i+mI)\phi. }
```

利用 $`S^T=S`$、$`C^0{}^T=-C^0`$ 和分部积分，可以验证

```math
H^\dagger=H.
```

---

## 4. 主笔记 7.3：动量对易子的完整推导

### 4.1 设置

猜测

```math
P^i=\eta'\int d^3y\,\phi_a(y)\partial_i^y\phi_a(y).
```

空间 Heisenberg 方程：

```math
\frac{\partial\phi_c}{\partial x^i} =-i[P^i,\phi_c].
```

### 4.2 计算对易子

```math
[P^i,\phi_c] =\eta'\int d^3y\, [\phi_a\partial_i^y\phi_a,\phi_c].
```

用同样的双线性恒等式：

```math
\begin{aligned} [\phi_a\partial_i^y\phi_a,\phi_c] &=\phi_a\partial_i^y\{\phi_a,\phi_c\} -\{\phi_a,\phi_c\}\partial_i^y\phi_a. \end{aligned}
```

等时代入

```math
\{\phi_a(y),\phi_c(x)\}=\delta_{ac}\delta^3(y-x).
```

第一项：

```math
\phi_a\partial_i^y\left(\delta_{ac}\delta^3(y-x)\right) =\phi_c\partial_i^y\delta^3(y-x).
```

积分并分部积分：

```math
\int d^3y\,\phi_c(y)\partial_i^y\delta^3(y-x) =-\partial_i\phi_c(x).
```

第二项：

```math
-\int d^3y\,\delta_{ac}\delta^3(y-x)\partial_i^y\phi_a(y) =-\partial_i\phi_c(x).
```

两项相加：

```math
[P^i,\phi_c] =-2\eta'\partial_i\phi_c.
```

**关键点**：这里没有矩阵 $`S`$，但导数同样作用在 $`\delta`$ 上；两项同号，给出因子 $`2`$。

### 4.3 确定 η'

要求

```math
-i[P^i,\phi_c]=\partial_i\phi_c.
```

代入：

```math
-i(-2\eta'\partial_i\phi_c) =2i\eta'\partial_i\phi_c =\partial_i\phi_c.
```

因此

```math
2i\eta'=1 \quad\Longrightarrow\quad \eta'=\frac{1}{2i}=-\frac{i}{2}.
```

所以

```math
\boxed{ P^i=-\frac{i}{2}\int d^3y\,\phi_a\partial_i\phi_a. }
```

同样由分部积分可以验证

```math
P^{i\dagger}=P^i.
```

---

## 5. 总结：四个计算的关键点

| 计算 | 关键步骤 | 易错点 |
| --- | --- | --- |
| 2.3 协变性 | $`f`$ 是 c-数；$`U^{-1}(AB-\sigma BA)U`$ 保持 $`\sigma`$-对易子结构；$`z=\Lambda w`$ 换变量 | 忘记 $ 〔原表此处截断〕 |
| 6.1 $`I_2`$ 极限 | 用动量积分；$`I(0,\mathbf{x})`$ 实且旋转不变；$`\partial_t I(0,\mathbf{x})=-\frac{i}{2}\delta^3`$ | 把 $`I_2(0,\mathbf{x})`$ 的实发散误当成虚部；忘记 $`\partial_t`$ 的 $`i`$ 因子 |
| 7.2 $`H`$ 对易子 | $`[AB,C]=A\{B,C\}-\{A,C\}B`$；导数作用在 $`\delta`$ 上；$`C^0`$ 反对称、$`C^0C^i`$ 对称 | 漏掉导数项分部积分的负号，从而漏掉因子 $`2`$ |
| 7.3 $`P^i`$ 对易子 | 同样用双线性恒等式；两项同号 | 把 $`\eta'`$ 的 $`i`$ 因子算错 |

一句话概括：费米子双线性恒等式、等时反对易关系，以及“导数作用在 $`\delta`$ 上”，三者合起来给出

```math
\boxed{ \eta=\frac{i}{2}, \qquad \eta'=-\frac{i}{2}. }
```
