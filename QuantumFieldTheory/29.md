# 11月11日笔记：Majorana 理论

原稿：**Majorana Theory**，2026.11.11；源文件 QFT Note 20261111.pdf（13 页手写扫描）。 整理说明：本文按 Mark Srednicki 的记号与归一化约定重写，度规取 $`-+++`$。原稿中的 $`L(\Lambda)`$ 本文记为 $`D(\Lambda)`$；原稿用 $`\varphi`$ 表示标量场、$`\phi`$ 表示多分量场，本文沿用这一区分。方框内为关键结论；“整理者注”是对原稿笔误或跳步的补正。

## 0. 约定

采用自然单位 $`\hbar=c=1`$。度规、四维坐标与动量取

```math
\eta_{\mu\nu}=\eta^{\mu\nu}=\operatorname{diag}(-1,+1,+1,+1),
```

```math
x^\mu=(t,\mathbf{x}),\qquad k^\mu=(\omega,\mathbf{k}),\qquad k_\mu=(-\omega,\mathbf{k}).
```

因此

```math
k\cdot x=k_\mu x^\mu=-\omega t+\mathbf{k}\cdot\mathbf{x}, \qquad k^2=k_\mu k^\mu=-\omega^2+\mathbf{k}^2.
```

导数约定为

```math
\partial_\mu=(\partial_t,\nabla),\qquad \partial^\mu=(-\partial_t,\nabla),\qquad \partial^2=\partial_\mu\partial^\mu=-\partial_t^2+\nabla^2.
```

在壳条件写成

```math
k^2+m^2=0 \quad\Longleftrightarrow\quad \omega_{\mathbf{k}}=\sqrt{\mathbf{k}^2+m^2}.
```

洛伦兹生成元按 Srednicki 的方式归一化。对无穷小变换

```math
\Lambda^\mu{}_\nu=\delta^\mu{}_\nu+\theta^\mu{}_\nu, \qquad \theta_{\mu\nu}=-\theta_{\nu\mu},
```

有

```math
U(\Lambda)=1+\frac{i}{2}\theta_{\mu\nu}M^{\mu\nu}, \qquad D(\Lambda)=1+\frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}.
```

其中 $`M^{\mu\nu}`$ 是 Hilbert 空间上的生成元，$`S^{\mu\nu}`$ 是场表示上的生成元。

**归一化备注**：本讲只处理经典场与表示论，正文不出现模式展开。若按 Srednicki 后续章节量子化，使用

```math
\widetilde{dk}=\frac{d^3k}{(2\pi)^3\,2\omega_{\mathbf{k}}}, \qquad \langle \mathbf{k}|\mathbf{k}'\rangle =2\omega_{\mathbf{k}}(2\pi)^3\delta^3(\mathbf{k}-\mathbf{k}').
```

这些约定不影响本文的代数结构。

---

## 1. 自由场论的约束

### 1.1 一般形式

自由场论中所有项都是线性的，没有自相互作用。考虑 $`d=4`$ 的一般自由场论，要求：

1. 场方程由线性变换描述；

2. 作用量在正时庞加莱变换（proper orthochronous Poincaré）下不变，包括时空平移。

取 $`N`$ 个实分量 $`\phi_a(x)`$，$`a=1,\dots,N`$，写成列向量

```math
\phi(x)= \begin{pmatrix} \phi_1(x)\\ \vdots\\ \phi_N(x) \end{pmatrix}.
```

复场可以拆成两个实场，所以只需考虑实场。量子化后

```math
\phi_a^\dagger(x)=\phi_a(x),
```

即 $`\phi_a`$ 成为厄米算符。

最一般的自由场方程写成

```math
\boxed{(C^\mu\partial_\mu+m)\phi=0,}
```

其中 $`C^\mu`$ 是 $`N\times N`$ 实常数矩阵，$`m\ge 0`$。$`C^\mu`$ 为常数是时空平移不变性的要求。

### 1.2 Klein–Gordon 理论的五分量形式

Klein–Gordon 方程

```math
-\partial_\mu\partial^\mu\varphi+m^2\varphi=0
```

可以写成一阶的五分量形式。令

```math
\phi_1=\varphi,\qquad \phi_2=\frac{1}{m}\partial^0\varphi,\qquad \phi_3=\frac{1}{m}\partial^1\varphi,\qquad \phi_4=\frac{1}{m}\partial^2\varphi,\qquad \phi_5=\frac{1}{m}\partial^3\varphi.
```

则

```math
-\partial_0\phi_2-\partial_1\phi_3-\partial_2\phi_4-\partial_3\phi_5+m\phi_1=0,
```

并带有约束

```math
-\partial^0\varphi+m\phi_2=0,\qquad -\partial^i\varphi+m\phi_{i+2}=0 \quad(i=1,2,3).
```

这给出 K–G 方程的 $`N=5`$ 一阶形式。它说明 $`N=5`$ 是允许的，但这是一个可约表示，不是最小的 Majorana 理论。

### 1.3 平面波与 N 的取值

设方程有平面波解

```math
\phi(x)=u\,e^{ik\cdot(x-a)}+u^*\,e^{-ik\cdot(x-a)},
```

其中 $`u`$ 是常数列向量，$`a`$ 是固定四维矢量，用来标记某个时空点的相位；第二项是复共轭，保证 $`\phi(x)`$ 为实。

代入 $`(C^\mu\partial_\mu+m)\phi=0`$，得到

```math
(ik_\mu C^\mu+mI)u=0.
```

存在非零 $`u`$ 的条件是

```math
\det(ik_\mu C^\mu+mI)=0.
```

对健康的自由理论，这个行列式条件必须等价于在壳条件

```math
k^2+m^2=0.
```

在 $`d=4`$ 中，满足

```math
\frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}I
```

的实 Clifford 代数，其最小不可约实表示维数为 $`4`$。因此：

- $`N=1,2,3`$：不可能；

- $`N=4`$：存在唯一理论，称为 **Majorana 理论**（唯一到相似变换）；

- $`N>4`$：可以通过直和、增加分量等方式构造更多可约的自由理论；$`N=5`$ 的 K–G 分解就是一个例子。

**整理者注**：原稿在这一段先写“$`N=4`$ 有无穷多理论”，紧接着又写“$`N=4`$ 只有一个理论”。按上下文，应理解为：$`N=4`$ 的本质理论唯一，但有无穷多组等价的矩阵表示；$`N>4`$ 才有更多可约理论。

若作相似变换

```math
\phi=S\phi',
```

其中 $`S`$ 为实可逆矩阵，则

```math
(S^{-1}C^\mu S\partial_\mu+m)\phi'=0.
```

因此

```math
C'^\mu=S^{-1}C^\mu S
```

描述的是同一个理论。不同的 $`C^\mu`$ 若只差相似变换，就是同一理论的不同表示，而不是不同的理论。

---

## 2. N=4 的 Majorana 表示

取如下一组实矩阵。它与原笔记的表示只差矩阵符号或相似变换，物理内容相同：

```math
C^0= \begin{pmatrix} 0&0&0&1\\ 0&0&1&0\\ 0&-1&0&0\\ -1&0&0&0 \end{pmatrix}, \qquad C^1= \begin{pmatrix} 0&-1&0&0\\ -1&0&0&0\\ 0&0&0&1\\ 0&0&1&0 \end{pmatrix},
```

```math
C^2= \begin{pmatrix} 1&0&0&0\\ 0&-1&0&0\\ 0&0&1&0\\ 0&0&0&-1 \end{pmatrix}, \qquad C^3= \begin{pmatrix} 0&0&0&1\\ 0&0&1&0\\ 0&1&0&0\\ 1&0&0&0 \end{pmatrix}.
```

它们满足

```math
\boxed{\frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}I,}
```

等价地，

```math
(C^0)^2=-I,\qquad (C^1)^2=(C^2)^2=(C^3)^2=I,
```

并且当 $`\mu\ne\nu`$ 时

```math
C^\mu C^\nu=-C^\nu C^\mu.
```

令

```math
K\equiv k_\mu C^\mu.
```

由 Clifford 代数，

```math
K^2=k_\mu k_\nu\frac12\{C^\mu,C^\nu\}=k^2I.
```

于是

```math
\det(ik_\mu C^\mu+mI) =\det(mI+iK) =(m^2+k^2)^2.
```

因此非零解条件正是

```math
k^2+m^2=0.
```

Majorana 方程为

```math
\boxed{(C^\mu\partial_\mu+m)\phi=0.}
```

### 2.1 化为 Klein–Gordon 方程

用 $`(C^\nu\partial_\nu-m)`$ 左乘 Majorana 方程：

```math
(C^\nu\partial_\nu-m)(C^\mu\partial_\mu+m)\phi=0.
```

展开：

```math
(C^\nu C^\mu\partial_\nu\partial_\mu-m^2)\phi=0.
```

由于 $`\partial_\nu\partial_\mu=\partial_\mu\partial_\nu`$，可以对称化：

```math
\left(\frac12\{C^\mu,C^\nu\}\partial_\mu\partial_\nu-m^2\right)\phi=0.
```

利用 Clifford 代数，

```math
(\eta^{\mu\nu}\partial_\mu\partial_\nu-m^2)\phi =(\partial^2-m^2)\phi=0.
```

在 $`-+++`$ 度规下显式为

```math
(\partial_t^2-\nabla^2+m^2)\phi=0.
```

所以 Majorana 方程的每个分量都满足 Klein–Gordon 方程；Majorana 方程是 K–G 方程的“开方”。

---

## 3. 洛伦兹变换与表示

### 3.1 标量场与 Majorana 场

标量场的变换规律为

```math
\phi'(x)=\phi(\Lambda^{-1}x).
```

Majorana 场多了一个 $`4\times4`$ 实矩阵 $`D(\Lambda)`$：

```math
\boxed{\phi'(x)=D(\Lambda)\phi(\Lambda^{-1}x),} \qquad D(\Lambda)\in GL(4,\mathbb{R}).
```

若 $`\Lambda=1`$，则 $`D(1)=I`$。连续两次变换给出

```math
\boxed{D(\Lambda_2\Lambda_1)=D(\Lambda_2)D(\Lambda_1).}
```

因此 $`D(\Lambda)`$ 是正时洛伦兹群的一个四维实表示。

### 3.2 无穷小变换

对

```math
\Lambda^\mu{}_\nu=\delta^\mu{}_\nu+\theta^\mu{}_\nu, \qquad \theta_{\mu\nu}=-\theta_{\nu\mu},
```

把 $`D`$ 展开为

```math
D(1+\theta)=I+\frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}.
```

由于 $`D`$ 是实矩阵、$`\theta_{\mu\nu}`$ 是实参数，$`S^{\mu\nu}`$ 必须为零或纯虚数。又由 $`\theta_{\mu\nu}`$ 的反对称性，只需考虑

```math
S^{\mu\nu}=-S^{\nu\mu}.
```

### 3.3 协变条件

要求变换后的场仍满足同一个 Majorana 方程：

```math
(C^\mu\partial_\mu+m)\phi'(x)=0.
```

令

```math
y=\Lambda^{-1}x.
```

则

```math
\frac{\partial}{\partial x^\mu} =(\Lambda^{-1})^\nu{}_\mu \frac{\partial}{\partial y^\nu}.
```

于是

```math
(C^\mu\partial_\mu+m)D(\Lambda)\phi(y) = D(\Lambda)\left[ (\Lambda^{-1})^\nu{}_\mu D^{-1}(\Lambda)C^\mu D(\Lambda) \frac{\partial}{\partial y^\nu} +m \right]\phi(y).
```

要使括号内回到 $`C^\nu\partial_\nu+m`$，必须有

```math
\boxed{D^{-1}(\Lambda)C^\mu D(\Lambda) =\Lambda^\mu{}_\nu C^\nu.}
```

这就是 Majorana 场的洛伦兹协变条件。

### 3.4 生成元 S

对无穷小变换，展开协变条件：

```math
D^{-1}C^\mu D =C^\mu+\frac{i}{2}\theta_{\rho\sigma}[C^\mu,S^{\rho\sigma}].
```

另一方面，

```math
\Lambda^\mu{}_\nu C^\nu =C^\mu+\theta^\mu{}_\nu C^\nu =C^\mu+\frac12\theta_{\rho\sigma} \left(\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho\right).
```

比较 $`\theta_{\rho\sigma}`$ 的系数，得到

```math
\boxed{[C^\mu,iS^{\rho\sigma}] =\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho.}
```

这个方程不能唯一决定 $`S^{\rho\sigma}`$。若 $`S`$ 与 $`S'`$ 都满足它，则

```math
[C^\mu,S^{\rho\sigma}-S'^{\rho\sigma}]=0.
```

由 $`C^\mu`$ 的不可约性，

```math
S^{\rho\sigma}-S'^{\rho\sigma}=bI.
```

再取

```math
\operatorname{Tr}S^{\rho\sigma}=0,
```

便得到 $`b=0`$。因此

```math
\boxed{S^{\mu\nu}=-\frac{i}{4}[C^\mu,C^\nu].}
```

直接代入 Clifford 代数可以验证它确实满足上式。

这些 $`S^{\mu\nu}`$ 满足洛伦兹代数

```math
\boxed{ [S^{\mu\nu},S^{\rho\sigma}] =i\left( \eta^{\mu\rho}S^{\nu\sigma} -\eta^{\nu\rho}S^{\mu\sigma} -\eta^{\mu\sigma}S^{\nu\rho} +\eta^{\nu\sigma}S^{\mu\rho} \right). }
```

因此 $`D(\Lambda)`$ 确实是洛伦兹群的四维旋量表示。

六个独立分量

```math
S^{01},\ S^{02},\ S^{03},\ S^{12},\ S^{23},\ S^{31}
```

的本征值为

```math
S^{ij}\ (i\ne j):\ \pm\frac12,\ \pm\frac12; \qquad S^{0i}:\ \pm\frac{i}{2},\ \pm\frac{i}{2}.
```

这已经说明它不是矢量表示（矢量应为 $`0,\pm1`$），而是旋量表示。

---

## 4. 自旋的确定

如何确定一个场的自旋？测量一个没有外部轨道角动量的单粒子本征态的角动量；若结果不为零，这个内部角动量就是自旋。

对场作无穷小旋转。整体对称变换的生成元记为 $`M^{\mu\nu}`$：

```math
U(\Lambda)=1+\frac{i}{2}\theta_{\mu\nu}M^{\mu\nu}, \qquad M^{\mu\nu}=-M^{\nu\mu}.
```

取

```math
M^{12}=J_3,\qquad M^{23}=J_1,\qquad M^{31}=J_2, \qquad M^{i0}=K_i.
```

由洛伦兹代数得到

```math
[J_i,J_j]=i\epsilon_{ijk}J_k,
```

```math
[J_i,K_j]=i\epsilon_{ijk}K_k,
```

```math
[K_i,K_j]=-i\epsilon_{ijk}J_k.
```

定义

```math
N_i=\frac12(J_i-iK_i), \qquad N_i^\dagger=\frac12(J_i+iK_i).
```

则

```math
[N_i,N_j]=i\epsilon_{ijk}N_k,
```

```math
[N_i^\dagger,N_j^\dagger]=i\epsilon_{ijk}N_k^\dagger,
```

```math
[N_i,N_j^\dagger]=0.
```

所以洛伦兹代数分裂为两个独立的 $`SU(2)`$。不可约表示用

```math
(S_L,S_R)
```

标记，维数为

```math
D=(2S_L+1)(2S_R+1).
```

| $`S_L`$ | $`S_R`$ | $`D`$ | 对象 |
| --- | --- | --- | --- |
| $`0`$ | $`0`$ | $`1`$ | 标量 |
| $`\frac12`$ | $`0`$ | $`2`$ | 左手旋量 |
| $`0`$ | $`\frac12`$ | $`2`$ | 右手旋量 |
| $`\frac12`$ | $`\frac12`$ | $`4`$ | 四维矢量 |

Majorana 场是四维的，可以分解为两个二维不可约表示：

```math
\psi_L= \begin{pmatrix} \phi_1+i\phi_2\\ \phi_3+i\phi_4 \end{pmatrix}, \qquad \psi_R= \begin{pmatrix} \phi_1-i\phi_2\\ \phi_3-i\phi_4 \end{pmatrix}.
```

即

```math
(1/2,0)\oplus(0,1/2).
```

由于 $`\phi_a`$ 是实场，

```math
\psi_R=\psi_L^*.
```

---

## 5. 角动量与自旋 1/2

### 5.1 场算符与生成元的对易子

场在 Hilbert 空间上的变换为

```math
U(\Lambda)^{-1}\phi_a(x)U(\Lambda) =D_{ab}(\Lambda)\phi_b(\Lambda^{-1}x).
```

对无穷小变换展开：

```math
\left(I-\frac{i}{2}\theta_{\mu\nu}M^{\mu\nu}\right) \phi_a(x) \left(I+\frac{i}{2}\theta_{\mu\nu}M^{\mu\nu}\right) = \left(\delta_{ab}+\frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}_{ab}\right) \phi_b(x^\mu-\theta^\mu{}_\nu x^\nu).
```

把右边 Taylor 展开到一阶，比较系数，得到

```math
\boxed{ [\phi_a(x),M^{\mu\nu}] =\frac1i\left(x^\mu\partial^\nu-x^\nu\partial^\mu\right)\phi_a(x) +\sum_b S^{\mu\nu}_{ab}\phi_b(x). }
```

第一项是轨道角动量，第二项是内禀自旋。

对 $`J_3=M^{12}`$，

```math
[\phi_a,J_3] =\frac1i\left(x^1\partial^2-x^2\partial^1\right)\phi_a +\sum_b S^{12}_{ab}\phi_b.
```

### 5.2 O1 与 O2

定义空间积分算符

```math
O_1(t)=\int d^3x\,\left(\phi_1+i\phi_2\right), \qquad O_2(t)=\int d^3x\,\left(\phi_3+i\phi_4\right).
```

轨道角动量项是全导数，积分后消失（假设场在无穷远足够快衰减）。由 $`S^{12}`$ 的作用

```math
S^{12}(e_1+ie_2)=+\frac12(e_1+ie_2), \qquad S^{12}(e_3+ie_4)=-\frac12(e_3+ie_4),
```

得到

```math
\boxed{ [J_3,O_1]=-\frac12O_1, \qquad [J_3,O_2]=+\frac12O_2. }
```

**整理者注**：原稿第二个对易子也写成 $`-1/2`$，但紧接着的 $`(s+1/2)`$ 以及下一页 $`\psi_L`$ 的定义都要求 $`+1/2`$。这里已改正。

于是，若

```math
J_3|s\rangle=s|s\rangle,
```

则

```math
J_3\left(O_1|s\rangle\right) =\left(s-\frac12\right)O_1|s\rangle,
```

```math
J_3\left(O_2|s\rangle\right) =\left(s+\frac12\right)O_2|s\rangle.
```

所以 $`O_1,O_2`$ 分别把 $`J_3`$ 降低、升高半个单位。

### 5.3 自旋 1/2 的 Casimir 检验

取被所有 $`J_i`$ 湮灭的态 $`|s\rangle`$（真空或标量态）：

```math
J_i|s\rangle=0.
```

则

```math
\left(J_1^2+J_2^2+J_3^2\right)O_1|s\rangle =\frac12\left(\frac12+1\right)O_1|s\rangle =\frac34O_1|s\rangle,
```

```math
\left(J_1^2+J_2^2+J_3^2\right)O_2|s\rangle =\frac12\left(\frac12+1\right)O_2|s\rangle =\frac34O_2|s\rangle.
```

因此 $`O_1|s\rangle`$、$`O_2|s\rangle`$ 都是自旋 $`1/2`$ 的态。Majorana 场描述的是自旋 $`1/2`$ 的粒子。

---

## 6. 左手与右手旋量

$`\psi_L`$ 与 $`\psi_R`$ 独立变换：

```math
U(\Lambda)^{-1}\psi_L(x)U(\Lambda) =D_L(\Lambda)\psi_L(\Lambda^{-1}x),
```

```math
U(\Lambda)^{-1}\psi_R(x)U(\Lambda) =D_R(\Lambda)\psi_R(\Lambda^{-1}x),
```

其中

```math
D_L(1+\theta)=I+\frac{i}{2}\theta_{\mu\nu}S_L^{\mu\nu}, \qquad D_R(1+\theta)=I+\frac{i}{2}\theta_{\mu\nu}S_R^{\mu\nu}.
```

由于

```math
\psi_L=\psi_R^*,
```

必有

```math
D_R(\Lambda)=D_L(\Lambda)^*, \qquad \boxed{S_R^{\mu\nu}=-S_L^{\mu\nu*}.}
```

**整理者注**：原稿写的是 $`S_R^{\mu\nu}=S_L^{\mu\nu*}`$（少一个负号）。由 $`D_R=D_L^*`$ 和 $`D=1+\frac{i}{2}\theta S`$ 可知，复共轭会给出 $`-S_L^*`$，故这里取负号。它不影响“$`\psi_R`$ 是 $`\psi_L`$ 的复共轭”这一事实。

Pauli 矩阵取

```math
\sigma_1= \begin{pmatrix} 0&1\\ 1&0 \end{pmatrix}, \qquad \sigma_2= \begin{pmatrix} 0&-i\\ i&0 \end{pmatrix}, \qquad \sigma_3= \begin{pmatrix} 1&0\\ 0&-1 \end{pmatrix}.
```

在本文的表示中，左手旋量的生成元为

```math
S_L^{i0}=\frac{i}{2}\sigma_i, \qquad S_L^{ij}=\frac12\epsilon^{ijk}\sigma_k.
```

也就是

```math
S_L^{10}=\frac{i}{2}\sigma_1, \qquad S_L^{23}=\frac12\sigma_1, \qquad S_L^{31}=\frac12\sigma_2, \qquad S_L^{12}=\frac12\sigma_3.
```

旋转由 $`\sigma_i/2`$ 生成，boost 生成元为 $`S_L^{i0}=i\sigma_i/2`$（等价地 $`S_L^{0i}=-i\sigma_i/2`$）；这正是左手 Weyl 旋量的变换规律。$`\psi_R`$ 的生成元是 $`S_R=-S_L^*`$，因此 $`\psi_R`$ 是右手 Weyl 旋量。

**约定说明**：boost 生成元的整体符号取决于 $`\theta_{0i}`$ 的符号约定；旋转部分 $`S_L^{ij}=\frac12\epsilon^{ijk}\sigma_k`$ 与这个符号约定无关。

于是 Majorana 场可以写成

```math
\psi_L\oplus\psi_R,
```

即左手 Weyl 旋量与右手 Weyl 旋量的直和。它的四个实分量正好是 $`\psi_L`$ 的两个复分量。

---

## 7. 与 Srednicki 归一化的对接

本讲没有做正则量子化，所以正文没有出现 $`a(\mathbf{k}),a^\dagger(\mathbf{k})`$。若按 Srednicki 的方案继续，采用洛伦兹不变测度

```math
\widetilde{dk}=\frac{d^3k}{(2\pi)^3\,2\omega_{\mathbf{k}}},
```

以及单粒子态归一化

```math
\langle \mathbf{k}|\mathbf{k}'\rangle =2\omega_{\mathbf{k}}(2\pi)^3 \delta^3(\mathbf{k}-\mathbf{k}').
```

实标量场的模式展开为

```math
\varphi(x) =\int\widetilde{dk}\left[ a(\mathbf{k})e^{ik\cdot x} +a^\dagger(\mathbf{k})e^{-ik\cdot x} \right], \qquad k^0=\omega_{\mathbf{k}}.
```

Majorana 场逐分量同理，只是带有旋量指标；由于它是实场，只有一组产生、湮灭算符。

---

## 8. 原稿页码索引

| 原稿页 | 内容 |
| --- | --- |
| p.1 | 自由场论的约束；K–G 的五分量形式 |
| p.2 | Majorana 方程；平面波；行列式条件 |
| p.3 | $`N=1,2,3`$ 不可能；$`N=4`$；相似变换 |
| p.4 | $`C^\mu`$ 矩阵；Clifford 代数；行列式 |
| p.5 | 化为 K–G；标量场与 Majorana 场的洛伦兹变换 |
| p.6 | 表示性质；无穷小生成元 |
| p.7 | $`S^{\mu\nu}`$ 纯虚；$`[C,iS]`$；协变条件 |
| p.8 | $`S^{\mu\nu}`$ 的解；洛伦兹代数；自旋问题 |
| p.9 | 角动量生成元；两个 $`SU(2)`$ |
| p.10 | 表示表；$`\psi_L,\psi_R`$ 分解 |
| p.11 | 场算符变换；$`[\phi,M^{\mu\nu}]`$ |
| p.12 | $`O_1,O_2`$；自旋 $`1/2`$ |
| p.13 | $`\psi_L,\psi_R`$ 独立变换；Pauli 矩阵；$`S_L^{\mu\nu}`$ |

---

## 小结

1. 最一般的线性自由场论写成 $`(C^\mu\partial_\mu+m)\phi=0`$。要求行列式条件只给出 $`k^2+m^2=0`$，在 $`d=4`$ 中最小不可约实表示是四维的，这就是 Majorana 理论。

2. $`C^\mu`$ 满足 $`\frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}I`$，从而 $`\det(ik\cdot C+mI)=(k^2+m^2)^2`$，且 Majorana 方程自动蕴含 Klein–Gordon 方程。

3. 洛伦兹协变要求 $`D^{-1}C^\mu D=\Lambda^\mu{}_\nu C^\nu`$，其无穷小形式给出 $`S^{\mu\nu}=-\frac{i}{4}[C^\mu,C^\nu]`$。

4. 角动量分析给出 $`[J_3,O_1]=-\frac12O_1`$、$`[J_3,O_2]=+\frac12O_2`$，Casimir 为 $`3/4`$，所以 Majorana 场自旋为 $`1/2`$。

5. 四维实 Majorana 场分解为左手与右手 Weyl 旋量：$`\psi_L=(\phi_1+i\phi_2,\phi_3+i\phi_4)`$，$`\psi_R=\psi_L^*`$。

---

## 参考

- 檀时钠：《QFT 笔记》Majorana 理论部分。

- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007, Ch. 2 and Ch. 36.
