# 11月16日笔记：Majorana 理论的量子化

原稿：**Quantization of the Majorana Theory**，2026.11.16；源文件 QFT Note 20261116.pdf（11 页手写扫描）。 整理说明：本文按 Mark Srednicki 的记号与归一化约定重写，度规取 $`-+++`$。$`C^\mu`$ 取上一讲的一组实矩阵（整体符号可按需重新约定）；本讲只用到它们的 Clifford 代数。含奇数个 $`C^0`$ 的项整体依赖于 $`C^0`$ 的符号约定，下文会说明。

## 0. 约定

采用自然单位 $`\hbar=c=1`$。度规与四维动量：

```math
\eta_{\mu\nu}=\operatorname{diag}(-1,+1,+1,+1), \qquad k^\mu=(\omega,\mathbf{k}), \qquad k_\mu=(-\omega,\mathbf{k}),
```

```math
k\cdot x=-\omega t+\mathbf{k}\cdot\mathbf{x}, \qquad k^2=-\omega^2+\mathbf{k}^2.
```

在壳条件：

```math
k^2+m^2=0 \quad\Longleftrightarrow\quad \omega_{\mathbf{k}}=\sqrt{\mathbf{k}^2+m^2}.
```

Majorana 场是四分量实场：

```math
\phi(x)= \begin{pmatrix} \phi_1(x)\\ \phi_2(x)\\ \phi_3(x)\\ \phi_4(x) \end{pmatrix}, \qquad \phi_a^\dagger(x)=\phi_a(x).
```

它满足 Majorana 方程

```math
\boxed{(C^\mu\partial_\mu+m)\phi=0,}
```

其中 $`C^\mu`$ 是实常数矩阵，满足

```math
\frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}I.
```

本讲反复使用“$`\sigma`$-对易子”：

```math
\boxed{[A,B]_\sigma\equiv AB-\sigma BA,} \qquad \sigma=\pm1.
```

$`\sigma=+1`$ 是普通对易子，$`\sigma=-1`$ 是反对易子。

Fourier 变换约定为

```math
f(x)=\int\frac{d^4k}{(2\pi)^4}\tilde f(k)e^{ikx}, \qquad \tilde f(k)=\int d^4x\,f(x)e^{-ikx}.
```

**关于 **$`C^0`$** 的符号**：以下公式按手稿的 $`C^0`$ 符号写出。若把 $`C^0`$ 整体变号，所有含奇数个 $`C^0`$ 的项（例如 $`\xi_1,\xi_3`$ 和 $`\tilde f`$ 中的 $`k\!\!\!/`$ 项）整体变号；$`f(x)`$、等时反对易关系、Hamiltonian 等物理结果不变。

---

## 1. σ-对易子与微观因果性

定义

```math
[\phi_a(x),\phi_b(y)]_\sigma=f_{ab}(x-y).
```

这里已经用了时空平移不变性：右边只依赖于 $`x-y`$。

要求类空间隔上 $`\sigma`$-对易：

```math
\boxed{f_{ab}(x-y)=0,\qquad (x-y)^2>0.}
```

**物理动机**：类空间隔上的两个局域算符应当（反）对易，否则会破坏微观因果性。这里先把它作为假设，随后会看到只有 $`\sigma=-1`$ 才能避免 $`\phi`$ 变成经典对易场。

把 $`\sigma`$-对易子与 Majorana 方程取对易：

```math
[C^\mu_{ac}\partial_\mu\phi_c(x)+m\phi_a(x),\phi_b(0)]_\sigma=0.
```

由于 $`C^\mu_{ac}`$、$`m`$ 是常数，可以提到外面：

```math
C^\mu_{ac}\partial_\mu[\phi_c(x),\phi_b(0)]_\sigma +m[\phi_a(x),\phi_b(0)]_\sigma=0.
```

代入 $`f_{ab}`$：

```math
\boxed{C^\mu_{ac}\partial_\mu f_{cb}(x)+m f_{ab}(x)=0.}
```

写成矩阵形式：

```math
\boxed{C^\mu\partial_\mu f(x)+m f(x)=0,}
```

其中 $`f(x)`$ 是以 $`a,b`$ 为指标的 $`4\times4`$ 矩阵。

---

## 2. Fourier 变换与质量壳

把 Fourier 变换代入方程：

```math
C^\mu\partial_\mu\int\frac{d^4k}{(2\pi)^4}\tilde f(k)e^{ikx} +m\int\frac{d^4k}{(2\pi)^4}\tilde f(k)e^{ikx}=0.
```

因为 $`\partial_\mu e^{ikx}=ik_\mu e^{ikx}`$，得到

```math
\int\frac{d^4k}{(2\pi)^4} \left(ik_\mu C^\mu+mI\right)\tilde f(k)e^{ikx}=0.
```

由于 $`e^{ikx}`$ 线性无关，

```math
\boxed{(ik_\mu C^\mu+mI)\tilde f(k)=0.}
```

### 2.1 质量壳

上一讲已经算出

```math
\det(ik_\mu C^\mu+mI)=(k^2+m^2)^2.
```

因此 $`\tilde f(k)`$ 可以非零，仅当

```math
k^2+m^2=0.
```

也就是说，$`\tilde f(k)`$ 的支撑在质量壳上。

### 2.2 Hermiticity

由 $`\phi_a^\dagger=\phi_a`$，有

```math
f_{ab}^*(x-y) =[\phi_a(x),\phi_b(y)]_\sigma^\dagger =f_{ba}(y-x).
```

**推导**：

```math
\begin{aligned} [\phi_a(x),\phi_b(y)]_\sigma^\dagger &=(\phi_a\phi_b-\sigma\phi_b\phi_a)^\dagger\\ &=\phi_b^\dagger\phi_a^\dagger-\sigma\phi_a^\dagger\phi_b^\dagger\\ &=\phi_b\phi_a-\sigma\phi_a\phi_b\\ &=[\phi_b(y),\phi_a(x)]_\sigma. \end{aligned}
```

因此

```math
f_{ab}^*(x)=f_{ba}(-x).
```

对 $`x`$ 作 Fourier 变换：

```math
\tilde f_{ab}^*(k)=\tilde f_{ba}(-k).
```

写成矩阵：

```math
\boxed{\tilde f(k)^\dagger=\tilde f(-k).}
```

**约定说明**：手稿在正能壳上把 $`\tilde f(k)`$ 当作 Hermitian 矩阵使用，即 $`\tilde f(k)^\dagger=\tilde f(k)`$。严格地说，完整的 Fourier 关系是 $`\tilde f(k)^\dagger=\tilde f(-k)`$；正、负能壳通过这个关系相连。下文在正能壳上取 Hermitian 部分，最后再用 $`\theta(\pm k^0)`$ 把两支拼起来。

### 2.3 Lorentz 协变性

场在洛伦兹变换下：

```math
U(\Lambda)^{-1}\phi_a(x)U(\Lambda) =L_{ac}(\Lambda)\phi_c(\Lambda^{-1}x).
```

因为 $`f_{ab}`$ 是 c-数，$`U^{-1}f_{ab}(x)U=f_{ab}(x)`$。于是

```math
\begin{aligned} f_{ab}(x) &=U(\Lambda)^{-1}[\phi_a(x),\phi_b(0)]_\sigma U(\Lambda)\\ &=[L_{ac}\phi_c(y),L_{bd}\phi_d(0)]_\sigma\\ &=L_{ac}(\Lambda)f_{cd}(y)L_{bd}(\Lambda), \end{aligned}
```

其中 $`y=\Lambda^{-1}x`$。写成矩阵：

```math
\boxed{f(x)=L(\Lambda)f(\Lambda^{-1}x)L(\Lambda)^T.}
```

等价地，令 $`x=\Lambda y`$：

```math
f(\Lambda y)=L(\Lambda)f(y)L(\Lambda)^T.
```

对 $`y`$ 作 Fourier 变换：

```math
\boxed{\tilde f(\Lambda k)=L(\Lambda)\tilde f(k)L(\Lambda)^T.}
```

**化简理由**：$`L_{bd}= (L^T)_{db}`$，所以 $`L_{ac}f_{cd}L_{bd}=L f L^T`$。这个式子说明 $`\tilde f(k)`$ 是一个“协变的矩阵值函数”。

---

## 3. 静止系中的 f

取

```math
k^\mu=(k^0,0,0,0).
```

纯旋转保持 $`k`$ 不变，因此协变性给出

```math
L(\Lambda)\tilde f(k)L(\Lambda)^T=\tilde f(k).
```

### 3.1 无穷小旋转

对纯旋转，

```math
L(\Lambda)=\exp\left(\frac{i}{2}\theta_{ij}S^{ij}\right), \qquad i,j\in\{1,2,3\}.
```

无穷小展开：

```math
L(\Lambda)=1+i\theta_1S^{23}+i\theta_2S^{31}+i\theta_3S^{12}.
```

代入协变性并保留一阶：

```math
\theta_1(S^{23}\tilde f+\tilde f S^{23T}) +\theta_2(S^{31}\tilde f+\tilde f S^{31T}) +\theta_3(S^{12}\tilde f+\tilde f S^{12T})=0.
```

因为 $`\theta_1,\theta_2,\theta_3`$ 任意，

```math
\boxed{ S^{23}\tilde f+\tilde f S^{23T}=0,\quad S^{31}\tilde f+\tilde f S^{31T}=0,\quad S^{12}\tilde f+\tilde f S^{12T}=0. }
```

这三个方程把 $`\tilde f`$ 限制为旋转不变的矩阵。

### 3.2 4×4 矩阵的完备基

可以验证，下面 16 个矩阵线性独立，构成 $`4\times4`$ 实矩阵的一组完备基：

```math
\tilde I,\qquad C^\mu\ (4),\qquad C^{\mu\nu}\ (6),\qquad C^5C^\mu\ (4),\qquad C^5.
```

其中

```math
C^{\mu\nu}\equiv[C^\mu,C^\nu], \qquad C^5\equiv C^0C^1C^2C^3.
```

由 Clifford 代数可得

```math
(C^5)^2=-I, \qquad \{C^5,C^\mu\}=0.
```

括号中的数字是各类矩阵的个数。手稿把第三组写成 $`C^{\mu\nu}C^\rho`$ 的 4 个独立组合；等价地，可以用 $`C^5C^\mu`$ 这 4 个矩阵。

个数：

```math
1+4+6+4+1=16.
```

在静止系中，旋转不变的组合只有四个：

```math
\tilde I,\qquad C^0,\qquad C^1C^2C^3,\qquad C^5.
```

**化简理由**：$`C^0`$ 在空间旋转下不变（它是“时间方向”的矩阵）；$`C^1C^2C^3`$ 和 $`C^5`$ 是空间旋转下的赝标量；$`\tilde I`$ 是标量。其余 $`C^i`$、$`C^{0i}`$、$`C^{ij}`$ 等带空间指标，旋转后会混合，不能单独满足 $`S\tilde f+\tilde f S^T=0`$。

因此可以写

```math
\boxed{ \tilde f(k^0,0,0,0) =2\pi\delta(k^{0\,2}-m^2) \left[ \xi_0\tilde I+\xi_1 C^0+\xi_2 C^1C^2C^3+\xi_3 C^5 \right]. }
```

$`\xi_0,\xi_1,\xi_2,\xi_3`$ 是待定系数。

### 3.3 Majorana 方程给出的约束

把上式代入

```math
(ik_0C^0+mI)\tilde f=0.
```

在正能壳 $`k^0=+m`$ 上，方程变成

```math
(I+iC^0)\tilde f=0.
```

利用

```math
(C^0)^2=-I,\qquad C^0C^1C^2C^3=C^5,\qquad C^0C^5=-C^1C^2C^3,
```

比较 $`I,C^0,C^1C^2C^3,C^5`$ 的系数，得到

```math
\boxed{ \xi_1=i\xi_0\operatorname{sgn}(k^0), \qquad \xi_3=i\xi_2\operatorname{sgn}(k^0). }
```

**化简理由**：$`C^0`$ 与 $`C^5`$ 反对易，与 $`C^1C^2C^3`$ 的乘积给出 $`C^5`$；代入后四个基矩阵的系数分别必须为零。$`\operatorname{sgn}(k^0)`$ 来自正、负能壳上 $`ik_0C^0`$ 的符号。

### 3.4 Hermiticity 进一步限制

在正能壳上取 $`\tilde f^\dagger=\tilde f`$，得到

```math
\xi_0^*=\xi_0, \qquad \xi_i^*=-\xi_i\quad(1\le i\le3).
```

结合

```math
\xi_3=i\xi_2\operatorname{sgn}(k^0),
```

可知 $`\xi_2`$ 必须为零；否则 $`\xi_3`$ 的虚部条件矛盾。因此

```math
\boxed{\xi_2=\xi_3=0.}
```

只剩下 $`\xi_0`$ 与 $`\xi_1`$，且 $`\xi_1=i\xi_0\operatorname{sgn}(k^0)`$。

### 3.5 正、负能壳

把 $`\xi_0`$ 在正、负能壳上的值分别记为 $`\alpha,\beta`$：

```math
\xi_0= \begin{cases} \alpha, & k^0=+m,\\ \beta, & k^0=-m. \end{cases}
```

则

```math
\xi_1=i\xi_0\operatorname{sgn}(k^0) = \begin{cases} i\alpha, & k^0=+m,\\ -i\beta, & k^0=-m. \end{cases}
```

因此

```math
\boxed{ \tilde f(k^0,0,0,0) =2\pi\delta(k^{0\,2}-m^2) \left[ \alpha(1+iC^0)\theta(k^0) +\beta(1-iC^0)\theta(-k^0) \right]. }
```

---

## 4. Boost 与坐标空间的 f(x)

### 4.1 任意 k

利用协变性

```math
\tilde f(\Lambda k)=L(\Lambda)\tilde f(k)L(\Lambda)^T,
```

把静止系的结果 boost 到任意 $`k`$。结果为

```math
\boxed{ \tilde f(k) =2\pi\delta(k^2+m^2) \frac{\alpha\theta(k^0)-\beta\theta(-k^0)}{m} \left(k\!\!\!/+im\right)C^0, }
```

其中

```math
k\!\!\!/\equiv k_\mu C^\mu.
```

**化简理由**：静止系的 $`1\pm iC^0`$ 在 boost 后变成 $`(k\!\!\!/+im)C^0`$ 的组合；$`\delta(k^{0\,2}-m^2)`$ 变成洛伦兹不变的 $`\delta(k^2+m^2)`$。整体系数用 $`m`$ 归一化，使静止系结果回到上式。

### 4.2 Fourier 逆变换

定义

```math
I(x)\equiv\int\widetilde{dp}\,e^{ipx} =\frac{m}{4\pi^2} \frac{K_1\!\left(m\sqrt{|\mathbf{x}|^2-(x^0-i\varepsilon)^2}\right)} {\sqrt{|\mathbf{x}|^2-(x^0-i\varepsilon)^2}},
```

其中

```math
\widetilde{dp}=\frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf{p}}}.
```

再定义

```math
\boxed{I_2(x)\equiv-\operatorname{Im}I(x).}
```

$`I_2(x)`$ 在 $`x^2\le0`$ 时非零，且

```math
I_2(-x)=-I_2(x).
```

对 $`\tilde f(k)`$ 作 Fourier 逆变换，得到

```math
\boxed{ f(x) =-\frac{2\alpha}{m} \frac{\partial I_2(x)}{\partial x^\mu} C^\mu C^0 +2\alpha I_2(x)C^0. }
```

**化简理由**：$`\delta(k^2+m^2)`$ 把 $`k^0`$ 积分固定到 $`\pm\omega_{\mathbf{k}}`$；$`\theta(k^0)`$ 与 $`\theta(-k^0)`$ 分别给出 $`I(x)`$ 与 $`I(-x)`$。利用 $`I_2=-\operatorname{Im}I`$ 和 $`I(-x)=I^*(x)`$，虚部组合成 $`I_2`$ 与 $`\partial I_2`$。

### 4.3 类空间隔上 f(x)=0

要求

```math
f(x)=0 \qquad (x^2>0).
```

在 $`x^2>0`$ 时，$`I(-x)=I(x)`$。把它代入含 $`\alpha,\beta`$ 的 $`f(x)`$：

```math
f(x) =i(\beta-\alpha) \left[ \frac{1}{m}\frac{\partial I(x)}{\partial x^\mu}C^\mu C^0 -I(x)C^0 \right].
```

要让它对所有类空 $`x`$ 为零，必须有

```math
\boxed{\alpha=\beta.}
```

于是

```math
\boxed{ \tilde f(k) =\frac{\alpha}{m}2\pi\delta(k^2+m^2) \operatorname{sgn}(k^0) \left(k\!\!\!/+im\right)C^0, }
```

**符号说明**：若把 $`C^0`$ 整体变号，则 $`K=k_\mu C^\mu`$ 中含 $`C^0`$ 的部分变号，上式应同时把 $`K+im`$ 换成 $`K-im`$，或整体乘 $`-1`$。这不影响 $`f(x)`$、等时反对易关系和 Hamiltonian 等物理结果。

```math
\boxed{ f(x) =-\frac{2\alpha}{m} \frac{\partial I_2(x)}{\partial x^\mu} C^\mu C^0 +2\alpha I_2(x)C^0. }
```

---

## 5. 自旋统计：为什么必须是反对易子

### 5.1 f 的转置性质

由 $`C^\mu C^0`$ 对称、$`C^0`$ 反对称，以及 $`I_2(-x)=-I_2(x)`$，可得

```math
\boxed{f(-x)=f(x)^T.}
```

写成指标：

```math
\boxed{f_{ba}(y-x)=f_{ab}(x-y).}
```

### 5.2 σ 的取值

由定义

```math
[\phi_b(y),\phi_a(x)]_\sigma=f_{ba}(y-x), \qquad [\phi_a(x),\phi_b(y)]_\sigma=f_{ab}(x-y).
```

利用 $`f_{ba}(y-x)=f_{ab}(x-y)`$：

```math
\phi_b\phi_a-\sigma\phi_a\phi_b = \phi_a\phi_b-\sigma\phi_b\phi_a.
```

移项：

```math
(1+\sigma)\left(\phi_b\phi_a-\phi_a\phi_b\right)=0.
```

即

```math
(1+\sigma)[\phi_b(y),\phi_a(x)]=0.
```

若 $`\sigma\ne-1`$，则 $`\phi_b(y)`$ 与 $`\phi_a(x)`$ 对易。这样 $`\phi`$ 就是一个普通的、对易的经典场，而不是量子费米场。

因此必须取

```math
\boxed{\sigma=-1.}
```

于是

```math
\boxed{ \{\phi_a(x),\phi_b(y)\}=f_{ab}(x-y). }
```

**物理结论**：Majorana 场必须用反对易子量子化。这正是自旋—统计定理的一个具体体现：自旋 $`1/2`$ 的场不能使用对易子。

---

## 6. 等时反对易关系与归一化

### 6.1 I2 的等时极限

当 $`t\to0`$ 时，

```math
I_2(t,\mathbf{x})\to0 \quad(\mathbf{x}\ne0),
```

```math
\frac{\partial I_2(t,\mathbf{x})}{\partial t} \to\frac12\delta^3(\mathbf{x}), \qquad \frac{\partial I_2(t,\mathbf{x})}{\partial x^i}\to0.
```

**化简理由**：$`I_2(x)`$ 的奇性集中在光锥上；等时极限只剩时间导数的 $`\delta`$ 函数。空间导数没有 $`\delta`$ 贡献。

### 6.2 等时反对易子

把等时极限代入 $`f(x)`$：

```math
\begin{aligned} \{\phi_a(0,\mathbf{x}),\phi_b(0,\mathbf{0})\} &=-\frac{2\alpha}{m}\cdot\frac12\delta^3(\mathbf{x})(C^0C^0)_{ab}\\ &=\frac{\alpha}{m}\delta^3(\mathbf{x})\delta_{ab}. \end{aligned}
```

这里用了 $`C^0C^0=-I`$。平移回一般时刻：

```math
\boxed{ \{\phi_a(t,\mathbf{x}),\phi_b(t,\mathbf{y})\} =\frac{\alpha}{m}\delta^3(\mathbf{x}-\mathbf{y})\delta_{ab}. }
```

### 6.3 确定 α

取 $`a=b`$、$`\mathbf{x}=\mathbf{y}`$：

```math
\{\phi_a(t,\mathbf{x}),\phi_a(t,\mathbf{x})\} =\frac{\alpha}{m}\delta^3(\mathbf{0}).
```

左边是 $`\phi_a^2+\phi_a^2=2\phi_a^2`$，是正定的；因此

```math
\alpha>0.
```

$`\alpha`$ 只改变场的整体振幅，是一个约定。取

```math
\boxed{\alpha=m}
```

得到标准的等时反对易关系：

```math
\boxed{ \{\phi_a(t,\mathbf{x}),\phi_b(t,\mathbf{y})\} =\delta_{ab}\delta^3(\mathbf{x}-\mathbf{y}). }
```

这就是 Majorana 场的正则量子化条件。

反过来，等时反对易关系加上 Majorana 方程，可以重新确定不等时的反对易子 $`f_{ab}(x-y)`$。

---

## 7. Hamiltonian 与动量

### 7.1 一阶时间演化方程

Majorana 方程：

```math
(C^0\partial_0+C^i\partial_i+m)\phi=0.
```

左乘 $`C^0`$：

```math
(C^0)^2\partial_0\phi+C^0C^i\partial_i\phi+mC^0\phi=0.
```

利用 $`(C^0)^2=-I`$：

```math
-\partial_0\phi+C^0C^i\partial_i\phi+mC^0\phi=0.
```

因此

```math
\boxed{ \frac{\partial\phi}{\partial t} =C^0C^i\partial_i\phi+mC^0\phi. }
```

分量形式：

```math
\frac{\partial\phi_a}{\partial t} =(C^0C^i)_{ab}\partial_i\phi_b+mC^0_{ab}\phi_b.
```

### 7.2 Hamiltonian

猜测

```math
H(t)=\eta\int d^3x\, \phi_a(x)\left[(C^0C^i)_{ab}\partial_i\phi_b(x)+mC^0_{ab}\phi_b(x)\right].
```

利用等时反对易关系计算 Heisenberg 方程。由于 $`C^0C^i`$ 对称、$`C^0`$ 反对称，双线性项的反对易子给出一个因子 $`2`$：

```math
i[H(t),\phi_a(x)] =-2i\eta\left[(C^0C^i)_{ab}\partial_i\phi_b+mC^0_{ab}\phi_b\right].
```

要求它等于 $`\partial_t\phi_a`$：

```math
-2i\eta=1 \quad\Longrightarrow\quad \eta=\frac{i}{2}.
```

因此

```math
\boxed{ H=\frac{i}{2}\int d^3x\, \phi^T C^0\left(C^i\partial_i+mI\right)\phi. }
```

等价地，

```math
\boxed{ H=\frac{i}{2}\int d^3x\, \phi_a\left[(C^0C^i)_{ab}\partial_i\phi_b+mC^0_{ab}\phi_b\right]. }
```

可以验证

```math
H^\dagger=H, \qquad \frac{dH}{dt}=0,
```

即 Hamiltonian 是厄米的且守恒。

### 7.3 动量

猜测

```math
P^i=\eta'\int d^3x\,\phi_a\partial_i\phi_a.
```

利用空间 Heisenberg 方程

```math
\frac{\partial\phi_a}{\partial x^i} =-i[P^i,\phi_a],
```

得到

```math
\eta'=-\frac{i}{2}.
```

因此

```math
\boxed{ P^i=-\frac{i}{2}\int d^3x\,\phi_a\partial_i\phi_a. }
```

可以验证

```math
P^{i\dagger}=P^i, \qquad \frac{dP^i}{dt}=0,
```

即动量算符是厄米的且守恒。

---

## 8. 动量空间与模式展开

### 8.1 动量空间的场方程

Fourier 变换：

```math
\phi(x)=\int\frac{d^4k}{(2\pi)^4}\tilde\phi(k)e^{ikx}.
```

代入 Majorana 方程：

```math
\boxed{(ik_\mu C^\mu+mI)\tilde\phi(k)=0.}
```

由 $`\phi_a^\dagger=\phi_a`$：

```math
\boxed{\tilde\phi_a(k)^\dagger=\tilde\phi_a(-k).}
```

### 8.2 在壳展开

在质量壳上，令

```math
k^0=\omega_{\mathbf{k}}=\sqrt{\mathbf{k}^2+m^2}.
```

对 $`k^0>0`$，

```math
\tilde\phi(k) =2\pi\delta(k^2+m^2) \left[ b_+(\mathbf{k})u_+(\mathbf{k}) +b_-(\mathbf{k})u_-(\mathbf{k}) \right].
```

对 $`k^0<0`$，利用 $`\tilde\phi(k)^\dagger=\tilde\phi(-k)`$：

```math
\tilde\phi(k) =2\pi\delta(k^2+m^2) \left[ b_+^\dagger(-\mathbf{k})u_+^*(-\mathbf{k}) +b_-^\dagger(-\mathbf{k})u_-^*(-\mathbf{k}) \right].
```

合并成

```math
\boxed{ \tilde\phi(k) =2\pi\delta(k^2+m^2) \left[ \theta(k^0)\sum_{s=\pm}b_s(\mathbf{k})u_s(\mathbf{k}) +\theta(-k^0)\sum_{s=\pm}b_s^\dagger(-\mathbf{k})u_s^*(-\mathbf{k}) \right]. }
```

### 8.3 坐标空间的模式展开

把 $`\tilde\phi(k)`$ 代回 Fourier 变换：

```math
\boxed{ \phi(x) =\sum_{s=\pm}\int\widetilde{dk} \left[ b_s(\mathbf{k})u_s(\mathbf{k})e^{ikx} +b_s^\dagger(\mathbf{k})u_s^*(\mathbf{k})e^{-ikx} \right], }
```

其中

```math
\widetilde{dk}=\frac{d^3k}{(2\pi)^3\,2\omega_{\mathbf{k}}}, \qquad k^0=\omega_{\mathbf{k}}.
```

**化简理由**：正频项 $`k^0=\omega_{\mathbf{k}}`$ 直接给出 $`e^{ikx}`$；负频项令 $`k^0=-\omega_{\mathbf{k}}`$，把 $`k\to-k`$ 后变成 $`b_s^\dagger(\mathbf{k})u_s^*(\mathbf{k})e^{-ikx}`$。$`\delta(k^2+m^2)`$ 消去 $`k^0`$ 积分，留下洛伦兹不变测度 $`\widetilde{dk}`$。

### 8.4 静止系自旋量

在静止系 $`p=(m,\mathbf{0})`$，旋量满足

```math
(imC^0+mI)u_s(\mathbf{0})=0 \quad\Longleftrightarrow\quad (I+iC^0)u_s(\mathbf{0})=0.
```

取

```math
\boxed{ u_+(\mathbf{0}) =\sqrt{\frac{m}{2}} \begin{pmatrix} -1\\ -i\\ 1\\ -i \end{pmatrix}, \qquad u_-(\mathbf{0}) =\sqrt{\frac{m}{2}} \begin{pmatrix} 1\\ -i\\ 1\\ i \end{pmatrix}. }
```

它们满足

```math
\boxed{ S_3u_s(\mathbf{0})=\frac{s}{2}u_s(\mathbf{0}), \qquad S_3=S_{12}=-\frac{i}{4}[C^1,C^2]. }
```

**约定说明**：手稿把这两个列向量的顺序写成相反（手稿的 $`u_+`$ 是这里的 $`u_-`$）。这里按 Srednicki 的习惯，把 $`S_3=+1/2`$ 的分量记为 $`u_+`$。两种标号只差一个交换，物理内容不变。

归一化：

```math
\boxed{ u_s^\dagger(\mathbf{0})u_{s'}(\mathbf{0}) =2m\delta_{ss'}. }
```

对任意动量，旋量由 boost 得到：

```math
\boxed{ u_s(\mathbf{k}) =L(\Lambda_{\mathbf{k}})u_s(\mathbf{0}), }
```

其中 $`\Lambda_{\mathbf{k}}`$ 把 $`(m,\mathbf{0})`$ 变到 $`(\omega_{\mathbf{k}},\mathbf{k})`$。它们满足

```math
(ik_\mu C^\mu+mI)u_s(\mathbf{k})=0, \qquad u_s^\dagger(\mathbf{k})u_{s'}(\mathbf{k}) =2\omega_{\mathbf{k}}\delta_{ss'}.
```

### 8.5 模式算符的反对易关系

由等时反对易关系和旋量的正交归一性，可以推出

```math
\boxed{ \{b_s(\mathbf{k}),b_{s'}(\mathbf{k}')\}=0, }
```

```math
\boxed{ \{b_s(\mathbf{k}),b_{s'}^\dagger(\mathbf{k}')\} =2\omega_{\mathbf{k}}(2\pi)^3 \delta^3(\mathbf{k}-\mathbf{k}')\delta_{ss'}. }
```

这正是 Srednicki 的归一化约定。

---

## 9. 小结

1. 假设 Majorana 场的 $`\sigma`$-对易子在类空间隔上为零，可以得到 $`f_{ab}(x-y)`$ 满足的 Majorana 方程。

2. Fourier 变换后，$`\tilde f(k)`$ 只在质量壳 $`k^2+m^2=0`$ 上非零。

3. 静止系的旋转不变性把 $`\tilde f`$ 限制为 $`I,C^0,C^1C^2C^3,C^5`$ 的线性组合；Majorana 方程和 Hermiticity 进一步只留下 $`\alpha(1+iC^0)`$ 与 $`\beta(1-iC^0)`$。

4. 类空间隔上 $`f(x)=0`$ 要求 $`\alpha=\beta`$；转置性质 $`f(-x)=f(x)^T`$ 迫使 $`\sigma=-1`$，即 Majorana 场必须用反对易子量子化。

5. 等时反对易关系为

```math
\{\phi_a(t,\mathbf{x}),\phi_b(t,\mathbf{y})\} =\delta_{ab}\delta^3(\mathbf{x}-\mathbf{y}),
```

6. 归一化取 $`\alpha=m`$。

7. Hamiltonian 与动量分别为

```math
H=\frac{i}{2}\int d^3x\,\phi^T C^0(C^i\partial_i+mI)\phi, \qquad P^i=-\frac{i}{2}\int d^3x\,\phi_a\partial_i\phi_a,
```

8. 二者都是厄米的且守恒。

9. 模式展开为

```math
\phi(x)=\sum_{s=\pm}\int\widetilde{dk} \left[b_s(\mathbf{k})u_s(\mathbf{k})e^{ikx} +b_s^\dagger(\mathbf{k})u_s^*(\mathbf{k})e^{-ikx}\right],
```

10. 其中 $`u_s(\mathbf{k})`$ 由静止系旋量 boost 得到，$`S_3u_s(\mathbf{0})=\frac{s}{2}u_s(\mathbf{0})`$。

---

## 10. 原稿页码索引

| 原稿页 | 内容 |
| --- | --- |
| p.1 | $`\sigma`$-对易子；平移不变性；类空为零；$`f`$ 的方程；Fourier 变换 |
| p.2 | 质量壳；Hermiticity；$`f_{ab}^*(x)=f_{ba}(-x)`$；洛伦兹变换 |
| p.3 | $`f`$ 的协变性；$`\tilde f(\Lambda k)=L\tilde fL^T`$ |
| p.4 | 静止系；纯旋转；$`S\tilde f+\tilde f S^T=0`$；4 个独立分量 |
| p.5 | 16 个基矩阵；$`\xi_0,\dots,\xi_3`$；Majorana 方程与 Hermiticity 的限制 |
| p.6 | 正负能壳 $`\alpha,\beta`$；boost；$`I(x)`$；$`f(x)`$ |
| p.7 | 类空 $`f=0`$ 迫使 $`\alpha=\beta`$；$`f(-x)=f^T`$；$`\sigma=-1`$ |
| p.8 | 等时极限；等时反对易子；$`\alpha>0`$；取 $`\alpha=m`$ |
| p.9 | 一阶时间演化；Hamiltonian；$`H^\dagger=H`$ |
| p.10 | 动量算符；$`P^{i\dagger}=P^i`$；动量空间 |
| p.11 | 模式展开；$`u_\pm(\mathbf{0})`$；$`S_3`$ 本征值 |

---

## 参考

- 檀时钠：《QFT 笔记》Majorana 理论及量子化部分。

- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007, Ch. 2, 36, 37.
