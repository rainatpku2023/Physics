# 11月23日笔记：Maxwell 理论的量子化

整理说明：这份笔记按 2026-11-23 手写稿整理，并参考檀时钠老师讲义第 60–64 页。约定与前面几讲一致：Srednicki 记号与归一化，度规取 $`-+++`$。

## 0. Maxwell 方程与场强

采用自然单位 $`\hbar=c=1`$。电磁场强张量：

```math
F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu, \qquad F_{\mu\nu}=-F_{\nu\mu}.
```

分量为

```math
F_{i0}=E_i, \qquad F_{0i}=-E_i, \qquad F_{ij}=\epsilon_{ijk}B_k.
```

等价地，

```math
F^{0i}=E_i, \qquad F^{ij}=\epsilon_{ijk}B_k.
```

Maxwell 方程写成

```math
\boxed{\partial_\nu F^{\mu\nu}=J^\mu,}
```

以及 Bianchi 恒等式

```math
\boxed{ \partial_\lambda F_{\mu\nu} +\partial_\mu F_{\nu\lambda} +\partial_\nu F_{\lambda\mu}=0. }
```

分量形式：

```math
\nabla\cdot\vec E=\rho, \qquad \nabla\times\vec B-\frac{\partial\vec E}{\partial t}=\vec J,
```

```math
\nabla\cdot\vec B=0, \qquad \nabla\times\vec E+\frac{\partial\vec B}{\partial t}=0.
```

自由电磁场（无电荷、无电流）：

```math
\boxed{ \partial_\nu F^{\mu\nu}=0, \qquad \partial_\lambda F_{\mu\nu} +\partial_\mu F_{\nu\lambda} +\partial_\nu F_{\lambda\mu}=0. }
```

---

## 1. 协变量子化的假设

### 1.1 σ-对易子

定义

```math
[A,B]_\sigma=AB-\sigma BA, \qquad \sigma=\pm1.
```

假设场强满足

```math
\boxed{ [F^{\mu\nu}(x),F^{\rho\sigma}(y)]_\sigma =f^{\mu\nu\rho\sigma}(x-y). }
```

右边是 c-数，并且只依赖于 $`x-y`$（平移不变性）。

要求类空间隔上为零：

```math
\boxed{ f^{\mu\nu\rho\sigma}(x-y)=0 \qquad \text{if }(x-y)^2>0. }
```

**物理动机**：类空间隔上的两个局域场应当（反）对易，否则会破坏微观因果性。

### 1.2 $`f`$ 的基本性质

由 $`F^{\mu\nu}`$ 的反对称性：

```math
\boxed{ f^{\mu\nu\rho\sigma} =-f^{\nu\mu\rho\sigma} =-f^{\mu\nu\sigma\rho}. }
```

由厄米性：

```math
\boxed{ f^{\mu\nu\rho\sigma*}(x) =f^{\rho\sigma\mu\nu}(-x). }
```

由自由 Maxwell 方程 $`\partial_\mu F^{\mu\nu}=0`$：

```math
[\partial_\mu F^{\mu\nu}(x),F^{\rho\sigma}(0)]_\sigma=0 \quad\Longrightarrow\quad \boxed{ \partial_\mu f^{\mu\nu\rho\sigma}(x)=0. }
```

同理，由 $`F`$ 的另一个指标：

```math
\boxed{ \partial_\sigma f^{\mu\nu\rho\sigma}(x)=0. }
```

由 Bianchi 恒等式：

```math
\boxed{ \partial_\lambda f^{\mu\nu\rho\sigma} +\partial_\mu f^{\nu\lambda\rho\sigma} +\partial_\nu f^{\lambda\mu\rho\sigma}=0. }
```

### 1.3 Lorentz 变换

电磁场的变换规律：

```math
U(\Lambda)^{-1}F^{\mu\nu}(x)U(\Lambda) =\Lambda^\mu{}_\alpha\Lambda^\nu{}_\beta F^{\alpha\beta}(\Lambda^{-1}x).
```

因为 $`f`$ 是 c-数，$`U^{-1}fU=f`$。于是

```math
\boxed{ f^{\mu\nu\rho\sigma}(x) =\Lambda^\mu{}_{\mu'}\Lambda^\nu{}_{\nu'} \Lambda^\rho{}_{\rho'}\Lambda^\sigma{}_{\sigma'} f^{\mu'\nu'\rho'\sigma'}(\Lambda^{-1}x). }
```

### 1.4 宇称

宇称变换矩阵：

```math
P^\mu{}_\nu= \operatorname{diag}(+1,-1,-1,-1)^\mu{}_\nu.
```

电场是极矢量，磁场是轴矢量：

```math
U(P)^{-1}\vec E(x)U(P)=-\vec E(P^{-1}x), \qquad U(P)^{-1}\vec B(x)U(P)=+\vec B(P^{-1}x).
```

因此

```math
U(P)^{-1}F^{\mu\nu}(x)U(P) =P^\mu{}_\rho P^\nu{}_\sigma F^{\rho\sigma}(P^{-1}x),
```

从而

```math
\boxed{ f^{\mu\nu\rho\sigma}(x) =P^\mu{}_{\mu'}P^\nu{}_{\nu'}P^\rho{}_{\rho'}P^\sigma{}_{\sigma'} f^{\mu'\nu'\rho'\sigma'}(P^{-1}x). }
```

**用途**：宇称会把 $`f`$ 的分解中“宇称奇”的部分去掉，最后只剩下横向的 $`T`$ 结构。

---

## 2. Fourier 变换与光锥上的分解

### 2.1 Fourier 变换

定义

```math
f^{\mu\nu\rho\sigma}(x) =\int\frac{d^4k}{(2\pi)^4} e^{ikx}\tilde f^{\mu\nu\rho\sigma}(k).
```

由前面的性质：

```math
\boxed{ \tilde f^{\mu\nu\rho\sigma}(k) =-\tilde f^{\nu\mu\rho\sigma}(k) =-\tilde f^{\mu\nu\sigma\rho}(k), }
```

```math
\boxed{ \tilde f^{\mu\nu\rho\sigma*}(k) =\tilde f^{\rho\sigma\mu\nu}(k), }
```

```math
\boxed{ k_\nu\tilde f^{\mu\nu\rho\sigma}(k)=0, \qquad k_\sigma\tilde f^{\mu\nu\rho\sigma}(k)=0, }
```

以及

```math
\boxed{ k^\lambda\tilde f^{\mu\nu\rho\sigma}(k) +k^\mu\tilde f^{\nu\lambda\rho\sigma}(k) +k^\nu\tilde f^{\lambda\mu\rho\sigma}(k)=0. }
```

由 $`k_\nu\tilde f^{\mu\nu\rho\sigma}=0`$ 和 $`k^2`$ 的缩并：

```math
k_\mu k_\nu\tilde f^{\mu\nu\rho\sigma}=0.
```

但 $`k_\mu k_\nu`$ 关于 $`\mu\leftrightarrow\nu`$ 对称，而 $`\tilde f^{\mu\nu}`$ 反对称，所以这个式子自动为零，不能给出 $`k^2=0`$。要用 Bianchi 恒等式：对 Bianchi 再缩并 $`k_\lambda`$，得到

```math
k^2\tilde f^{\mu\nu\rho\sigma}(k)=0.
```

因此

```math
\boxed{ k^2=0 \quad\text{or}\quad \tilde f^{\mu\nu\rho\sigma}(k)=0. }
```

即 $`\tilde f`$ 的支撑在光锥上。

### 2.2 光锥上的分解

在 $`\vec k\ne0`$ 时，可以把 $`\tilde f`$ 写成

```math
\tilde f^{\mu\nu\rho\sigma}(k) = \left[ h_+^{\mu\nu\rho\sigma}(\vec k)\theta(k^0) +h_-^{\mu\nu\rho\sigma}(\vec k)\theta(-k^0) \right] 2\pi\delta(k^2) +Q^{\mu\nu\rho\sigma}(k).
```

其中 $`h_\pm`$ 是未来/过去光锥上的“极化”结构，$`Q`$ 是 $`k=0`$ 附近的接触项。

**为什么有接触项**：电磁场没有质量 gap，$`k=0`$ 点不能忽略。$`Q^{\mu\nu\rho\sigma}`$ 是一个满足 $`\partial^2Q=0`$ 的多项式乘 $`\delta^{(4)}(k)`$ 的项，对应坐标空间的接触项。类空条件会把它排除。

在特殊参照系

```math
\vec k=(0,0,b), \qquad k^\mu=(\pm b,0,0,b),
```

绕 $`z`$ 轴旋转不变。把 $`F`$ 的 6 个独立分量排成 6 维列矢：

```math
\overline{01}=\overline{10}=1,\quad \overline{02}=\overline{20}=2,\quad \overline{03}=\overline{30}=3,
```

```math
\overline{23}=\overline{32}=4,\quad \overline{13}=\overline{31}=5,\quad \overline{12}=\overline{21}=6.
```

旋转不变性把 $`h_\pm`$ 化成两个 $`6\times6`$ 矩阵。它们由四个实参数 $`u,w,u',w'`$ 描述。一般 $`k`$ 下，boost 回去得到

```math
\boxed{ \tilde f^{\mu\nu\rho\sigma}(k) = \left\{ \left[uT^{\mu\nu\rho\sigma}(k)+iwS^{\mu\nu\rho\sigma}(k)\right]\theta(k^0) +\left[u'T^{\mu\nu\rho\sigma}(k)+iw'S^{\mu\nu\rho\sigma}(k)\right]\theta(-k^0) \right\} 2\pi\delta(k^2), }
```

其中

```math
\boxed{ T^{\mu\nu\rho\sigma}(k) = \left[g^{\mu\rho}k^\nu k^\sigma-(\mu\leftrightarrow\nu)\right] -(\rho\leftrightarrow\sigma), }
```

```math
\boxed{ S^{\mu\nu\rho\sigma}(k) = \frac12\Big( \epsilon^{\tau\nu\rho\sigma}k_\tau k^\mu +\epsilon^{\tau\mu\rho\sigma}k_\tau k^\nu -\epsilon^{\tau\mu\nu\sigma}k_\tau k^\rho -\epsilon^{\tau\mu\nu\rho}k_\tau k^\sigma \Big). }
```

### 2.3 宇称与类空条件

宇称变换下，$`T`$ 项是宇称偶的，$`S`$ 项是宇称奇的。电磁场是宇称偶的，所以

```math
\boxed{w=w'=0.}
```

于是只剩 $`T`$ 项：

```math
\tilde f^{\mu\nu\rho\sigma}(k) = \left[u\theta(k^0)+u'\theta(-k^0)\right] T^{\mu\nu\rho\sigma}(k)2\pi\delta(k^2).
```

再要求类空间隔上 $`f=0`$。坐标空间的 $`T`$ 项在类空区不为零，除非正、负频系数满足

```math
\boxed{u'+u=0.}
```

同时，类空条件把接触项 $`Q`$ 排除：

```math
\boxed{Q^{\mu\nu\rho\sigma}=0.}
```

于是

```math
\boxed{ \tilde f^{\mu\nu\rho\sigma}(k) = u\,T^{\mu\nu\rho\sigma}(k) \operatorname{sgn}(k^0)2\pi\delta(k^2). }
```

### 2.4 坐标空间的最终形式

对 $`\tilde f`$ 作 Fourier 逆变换，得到

```math
\boxed{ f^{\mu\nu\rho\sigma}(x) = \frac{iu}{2\pi}\operatorname{sgn}(x^0) \Big( g^{\mu\rho}\partial^\nu\partial^\sigma -g^{\mu\sigma}\partial^\nu\partial^\rho -g^{\nu\rho}\partial^\mu\partial^\sigma +g^{\nu\sigma}\partial^\mu\partial^\rho \Big) \delta(x^2). }
```

这就是电磁场的 Pauli–Jordan 对易函数。

由这个表达式可以验证

```math
\boxed{ f^{\rho\sigma\mu\nu}(-x) =-f^{\mu\nu\rho\sigma}(x). }
```

---

## 3. 自旋统计：为什么是 commutator

由 $`f^{\rho\sigma\mu\nu}(-x)=-f^{\mu\nu\rho\sigma}(x)`$：

```math
[F^{\rho\sigma}(y),F^{\mu\nu}(x)]_\sigma = -[F^{\mu\nu}(x),F^{\rho\sigma}(y)]_\sigma.
```

展开：

```math
F^{\rho\sigma}F^{\mu\nu} -\sigma F^{\mu\nu}F^{\rho\sigma} = -F^{\mu\nu}F^{\rho\sigma} +\sigma F^{\rho\sigma}F^{\mu\nu}.
```

移项：

```math
(1-\sigma) \left( F^{\mu\nu}(x)F^{\rho\sigma}(y) +F^{\rho\sigma}(y)F^{\mu\nu}(x) \right)=0.
```

如果 $`\sigma\ne1`$，则 $`\{F^{\mu\nu},F^{\rho\sigma}\}=0`$，电磁场变成反对易的费米场，与自旋 $`1`$ 矛盾。为了得到非零的玻色对易子，必须取

```math
\boxed{\sigma=1.}
```

即电磁场用**对易子**量子化：

```math
\boxed{ [F^{\mu\nu}(x),F^{\rho\sigma}(y)] =f^{\mu\nu\rho\sigma}(x-y). }
```

**结论**：电磁场是自旋 $`1`$ 的玻色场，必须用对易子，而不是反对易子。

---

## 4. 等时对易关系

令 $`x^0\to0`$。由 $`f`$ 的显式表达式，可以得到

```math
\boxed{ [E_i(t,\vec x),E_j(t,\vec y)]=0, }
```

```math
\boxed{ [B_i(t,\vec x),B_j(t,\vec y)]=0, }
```

```math
\boxed{ [E_i(t,\vec x),B_j(t,\vec y)] =-iu\,\epsilon_{ijk} \frac{\partial}{\partial x^k} \delta^3(\vec x-\vec y), }
```

```math
\boxed{ [B_i(t,\vec x),E_j(t,\vec y)] =+iu\,\epsilon_{ijk} \frac{\partial}{\partial x^k} \delta^3(\vec x-\vec y). }
```

**化简依据**：

```math
\operatorname{sgn}(x^0)\partial^0\partial^0\delta(x^2) \to0,
```

```math
\operatorname{sgn}(x^0)\partial^0\partial^i\delta(x^2) \to-2\pi\partial^i\delta^3(\vec x),
```

```math
\operatorname{sgn}(x^0)\partial^i\partial^j\delta(x^2) \to0.
```

---

## 5. Hamiltonian 与动量

### 5.1 Hamiltonian

猜测

```math
\boxed{ H(t)=\eta\int d^3x\,\left(\vec E^2+\vec B^2\right). }
```

利用等时对易关系和 Heisenberg 方程：

```math
\dot E_i=i[H,E_i], \qquad \dot B_i=i[H,B_i].
```

计算得到

```math
\boxed{ \dot E_i=2\eta u\,\epsilon_{ijk}\partial_jB_k, }
```

```math
\boxed{ \dot B_i=-2\eta u\,\epsilon_{ijk}\partial_jE_k. }
```

即

```math
\dot{\vec E}=2\eta u\,\nabla\times\vec B, \qquad \dot{\vec B}=-2\eta u\,\nabla\times\vec E.
```

与自由 Maxwell 方程

```math
\dot{\vec E}=\nabla\times\vec B, \qquad \dot{\vec B}=-\nabla\times\vec E
```

比较，必须有

```math
\boxed{2\eta u=1.}
```

取 $`\eta=\frac12`$，则

```math
\boxed{u=1.}
```

于是

```math
\boxed{ H=\frac12\int d^3x\,\left(\vec E^2+\vec B^2\right). }
```

### 5.2 动量

猜测

```math
P^i=\eta'\epsilon_{ijk}\int d^3x\,E_jB_k.
```

利用等时对易关系和 Heisenberg 方程：

```math
\frac{\partial E_j}{\partial x^i} =-i[P^i,E_j], \qquad \frac{\partial B_j}{\partial x^i} =-i[P^i,B_j].
```

计算得到

```math
\boxed{ \frac{\partial E_j}{\partial x^i} =\eta'\left(\partial_jE_i-\delta_{ij}\nabla\cdot\vec E\right), }
```

```math
\boxed{ \frac{\partial B_j}{\partial x^i} =\eta'\left(\partial_jB_i-\delta_{ij}\nabla\cdot\vec B\right). }
```

自由 Maxwell 方程给出

```math
\nabla\cdot\vec E=0, \qquad \nabla\cdot\vec B=0.
```

因此

```math
\boxed{\eta'=1.}
```

于是

```math
\boxed{ \vec P=\int d^3x\,\vec E\times\vec B. }
```

---

## 6. 物理自由度与模式展开

### 6.1 从 6 个分量到 2 个自由度

$`F^{\mu\nu}`$ 有 6 个独立分量。自由 Maxwell 方程给出约束：

```math
\boxed{ k_\nu\tilde F^{\mu\nu}(k)=0, }
```

以及 Bianchi 恒等式

```math
\boxed{ k^\mu\tilde F^{\nu\rho}(k) +k^\nu\tilde F^{\rho\mu}(k) +k^\rho\tilde F^{\mu\nu}(k)=0. }
```

这些约束把 6 个分量减少到 **2 个物理自由度**（每个质量壳上）。这两个自由度对应电磁场的两种横向极化。

记两个独立的极化张量为

```math
\epsilon_\lambda^{\mu\nu}(\vec k), \qquad \lambda=1,2.
```

它们满足

```math
\boxed{ \epsilon_\lambda^{\mu\nu} =-\epsilon_\lambda^{\nu\mu}, }
```

```math
\boxed{ k_\nu\epsilon_\lambda^{\mu\nu}=0, }
```

以及 Bianchi 恒等式

```math
\boxed{ k^\mu\epsilon_\lambda^{\nu\rho} +k^\nu\epsilon_\lambda^{\rho\mu} +k^\rho\epsilon_\lambda^{\mu\nu}=0. }
```

### 6.2 模式展开

电磁场强可以展开为

```math
\boxed{ F^{\mu\nu}(x) = \sum_{\lambda=1,2}\int\widetilde{dk} \left[ a_\lambda(\vec k)\epsilon_\lambda^{\mu\nu}(\vec k)e^{ikx} +a_\lambda^\dagger(\vec k)\epsilon_\lambda^{\mu\nu*}(\vec k)e^{-ikx} \right], }
```

其中

```math
\widetilde{dk}=\frac{d^3k}{(2\pi)^3\,2\omega_{\mathbf{k}}}, \qquad \omega_{\mathbf{k}}=|\vec k|.
```

**说明**：电磁场无质量，$`\omega_{\mathbf{k}}=|\vec k|`$。展开中只出现两个物理极化 $`\lambda=1,2`$；非物理的纵向和时间分量被约束掉。

---

## 7. 小结

1. 电磁场强满足 $`\partial_\nu F^{\mu\nu}=0`$ 和 Bianchi 恒等式；$`F_{i0}=E_i`$，$`F_{ij}=\epsilon_{ijk}B_k`$。

2. 假设 $`[F,F]_\sigma=f`$ 是 c-数、平移不变、类空为零。$`f`$ 满足波动方程、Bianchi、Lorentz 协变性和宇称约束。

3. Fourier 变换后 $`\tilde f`$ 的支撑在光锥 $`k^2=0`$ 上；旋转不变性、宇称和类空条件把 $`f`$ 化为

```math
f^{\mu\nu\rho\sigma}(x) =\frac{iu}{2\pi}\operatorname{sgn}(x^0) \big( g^{\mu\rho}\partial^\nu\partial^\sigma -g^{\mu\sigma}\partial^\nu\partial^\rho -g^{\nu\rho}\partial^\mu\partial^\sigma +g^{\nu\sigma}\partial^\mu\partial^\rho \big)\delta(x^2).
```

4. 由 $`f^{\rho\sigma\mu\nu}(-x)=-f^{\mu\nu\rho\sigma}(x)`$ 可知 $`\sigma=1`$：电磁场是玻色场，用对易子量子化。

5. 等时对易关系为

```math
[E_i,E_j]=[B_i,B_j]=0,
```

```math
[E_i(t,\vec x),B_j(t,\vec y)] =-iu\epsilon_{ijk}\partial_k\delta^3(\vec x-\vec y).
```

6. Hamiltonian 与动量：

```math
H=\frac12\int d^3x\,(\vec E^2+\vec B^2), \qquad \vec P=\int d^3x\,\vec E\times\vec B.
```

7. 与 Maxwell 方程比较，取 $`\eta=\frac12`$、$`u=1`$、$`\eta'=1`$。

8. 物理自由度只有 2 个；模式展开为

```math
F^{\mu\nu}(x)=\sum_{\lambda=1,2}\int\widetilde{dk} \left[ a_\lambda\epsilon_\lambda^{\mu\nu}e^{ikx} +a_\lambda^\dagger\epsilon_\lambda^{\mu\nu*}e^{-ikx} \right].
```

---

## 8. 对应讲义页码

| 讲义页 | 内容 |
| --- | --- |
| p.60 下半 | Maxwell 方程、$`F^{\mu\nu}`$、自由场 |
| p.61 | 协变对易子假设、$`f`$ 的性质、Lorentz/宇称 |
| p.62 | Fourier 变换、光锥分解、旋转不变性、$`T`$ 与 $`S`$ |
| p.63 | 最终 $`f`$、自旋统计、等时对易子、Hamiltonian |
| p.64 | 动量、2 个物理自由度、模式展开 |

---

## 参考

- 檀时钠：《QFT 笔记》第 60–64 页。

- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007, Ch. 54–55.
