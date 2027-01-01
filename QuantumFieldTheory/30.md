# Majorana 理论的计算细节 2026.11.11 （Deepseek）

配套文档：。  
本文只展开主笔记中跳步的计算，约定与主笔记完全一致：Srednicki 记号，度规取 $`-+++`$。每个关键化简都用“化简理由”标出。

## 0. 约定与常用事实

度规与四维动量：

```math
\eta_{\mu\nu}=\operatorname{diag}(-1,+1,+1,+1), \qquad k^\mu=(\omega,\mathbf{k}), \qquad k_\mu=(-\omega,\mathbf{k}),
```

```math
k^2=k_\mu k^\mu=-\omega^2+\mathbf{k}^2, \qquad \partial^2=\partial_\mu\partial^\mu=-\partial_t^2+\nabla^2.
```

在壳条件：

```math
k^2+m^2=0 \quad\Longleftrightarrow\quad \omega_{\mathbf{k}}=\sqrt{\mathbf{k}^2+m^2}.
```

$`C^\mu`$ 是实常数矩阵，满足 Clifford 代数

```math
\frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}I.
```

无穷小洛伦兹变换写成

```math
\Lambda^\mu{}_\nu=\delta^\mu{}_\nu+\theta^\mu{}_\nu, \qquad \theta_{\mu\nu}=-\theta_{\nu\mu},
```

场表示写成

```math
D(1+\theta)=I+\frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}, \qquad D^{-1}(1+\theta)=I-\frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}+O(\theta^2).
```

### 0.1 两个反复使用的化简

**(1) 反对称张量与对称张量缩并。**

因为 $`\theta_{\mu\nu}=-\theta_{\nu\mu}`$，对任意 $`X^{\mu\nu}`$ 都有

```math
\theta_{\mu\nu}X^{\mu\nu} =\theta_{\mu\nu}\frac12\left(X^{\mu\nu}-X^{\nu\mu}\right).
```

**化简理由**：$`\theta`$ 的对称部分为零，所以只有 $`X`$ 的反对称部分对缩并有贡献。实际计算时，可以把 $`\theta_{\mu\nu}`$ 的系数直接反对称化。

**(2) 偏导数的对称性。**

因为 $`\partial_\mu\partial_\nu=\partial_\nu\partial_\mu`$，对任意 $`X^{\mu\nu}`$ 都有

```math
\partial_\mu\partial_\nu X^{\mu\nu} =\partial_\mu\partial_\nu\frac12\left(X^{\mu\nu}+X^{\nu\mu}\right).
```

**化简理由**：偏导数可交换，所以只有 $`X`$ 的对称部分对二次缩并有贡献。这正是把 $`C^\nu C^\mu`$ 换成 $`\frac12\{C^\mu,C^\nu\}`$ 的依据。

### 0.2 $`C^\mu`$ 无迹

对任意固定的 $`\mu`$，取 $`\nu\ne\mu`$。由 Clifford 代数，

```math
C^\mu C^\nu+C^\nu C^\mu=2\eta^{\mu\nu}I=0.
```

因此

```math
C^\mu C^\nu=-C^\nu C^\mu.
```

又因为 $`(C^\nu)^2=\eta^{\nu\nu}I=\pm I`$，$`C^\nu`$ 可逆，于是

```math
C^\mu=-C^\nu C^\mu(C^\nu)^{-1}.
```

两边取迹：

```math
\operatorname{tr}C^\mu =-\operatorname{tr}\left(C^\nu C^\mu(C^\nu)^{-1}\right) =-\operatorname{tr}C^\mu.
```

所以

```math
\operatorname{tr}C^\mu=0.
```

从而

```math
\operatorname{tr}K=0, \qquad K\equiv k_\mu C^\mu.
```

**化简理由**：取迹在相似变换下不变；$`C^\mu`$ 相似于 $`-C^\mu`$，故迹必须为零。

---

## 1. $`C`$ 矩阵与 Clifford 代数

取主笔记中的一组实表示：

```math
C^0= \begin{pmatrix} 0&0&0&1\\ 0&0&1&0\\ 0&-1&0&0\\ -1&0&0&0 \end{pmatrix}, \qquad C^1= \begin{pmatrix} 0&-1&0&0\\ -1&0&0&0\\ 0&0&0&1\\ 0&0&1&0 \end{pmatrix},
```

```math
C^2= \begin{pmatrix} 1&0&0&0\\ 0&-1&0&0\\ 0&0&1&0\\ 0&0&0&-1 \end{pmatrix}, \qquad C^3= \begin{pmatrix} 0&0&0&1\\ 0&0&1&0\\ 0&1&0&0\\ 1&0&0&0 \end{pmatrix}.
```

### 1.1 平方

直接相乘：

```math
(C^0)^2= \begin{pmatrix} -1&0&0&0\\ 0&-1&0&0\\ 0&0&-1&0\\ 0&0&0&-1 \end{pmatrix} =-I.
```

例如 $`C^0`$ 的第一行 $`(0,0,0,1)`$ 乘 $`C^0`$ 的各列，只挑出第四行 $`(-1,0,0,0)`$；其余行同理。类似地，

```math
(C^1)^2=(C^2)^2=(C^3)^2=I.
```

### 1.2 反对易：以一个为例

计算 $`C^0C^1`$ 与 $`C^1C^0`$。因为 $`C^0`$ 的第 $`i`$ 行只有一个非零元，它作用在 $`C^1`$ 上相当于“取 $`C^1`$ 的某一行并可能加负号”：

```math
C^0C^1= \begin{pmatrix} 0&0&1&0\\ 0&0&0&1\\ 1&0&0&0\\ 0&1&0&0 \end{pmatrix},
```

```math
C^1C^0= \begin{pmatrix} 0&0&-1&0\\ 0&0&0&-1\\ -1&0&0&0\\ 0&-1&0&0 \end{pmatrix}.
```

两者相加为零：

```math
C^0C^1+C^1C^0=0.
```

其余五对 $`(0,2),(0,3),(1,2),(1,3),(2,3)`$ 同样逐项相乘可验。因此

```math
\{C^\mu,C^\nu\}=2\eta^{\mu\nu}I.
```

**化简理由**：这组 $`C^\mu`$ 是实矩阵，且每个矩阵只有一个非零元每行/每列，所以矩阵乘法可以转化为“取行/列并加符号”，不必真的做 $`4\times4`$ 的十六项求和。

### 1.3 $`K^2=k^2I`$

令

```math
K=k_\mu C^\mu.
```

则

```math
K^2 =k_\mu k_\nu C^\mu C^\nu.
```

因为 $`k_\mu k_\nu`$ 关于 $`\mu\leftrightarrow\nu`$ 对称，只有 $`C^\mu C^\nu`$ 的对称部分有贡献：

```math
K^2 =k_\mu k_\nu\frac12\{C^\mu,C^\nu\} =k_\mu k_\nu\eta^{\mu\nu}I =k^2I.
```

**化简理由**：$`k_\mu k_\nu`$ 对称，$`C^\mu C^\nu`$ 的反对称部分缩并后自动为零；所以可以直接用 $`\frac12\{C^\mu,C^\nu\}`$ 替换 $`C^\mu C^\nu`$。

### 1.4 行列式

由 $`K^2=k^2I`$，$`K`$ 的每个本征值 $`\lambda`$ 都满足

```math
\lambda^2=k^2.
```

设 $`s^2=k^2`$，则本征值只能是 $`+s`$ 或 $`-s`$。又由 0.2 节，$`\operatorname{tr}K=0`$，所以 $`+s`$ 与 $`-s`$ 的出现次数相等（按代数重数）；在四维空间中各出现两次。

于是

```math
\begin{aligned} \det(mI+iK) &=\prod_{j=1}^4(m+i\lambda_j)\\ &=(m+is)^2(m-is)^2\\ &=(m^2+s^2)^2\\ &=(m^2+k^2)^2. \end{aligned}
```

**化简理由**：不需要真的展开 $`4\times4`$ 行列式。先用 $`K^2=k^2I`$ 把本征值定下来，再用无迹条件定出重数，最后用本征值乘积写出行列式。$`s`$ 只是形式上的平方根，最后只出现 $`s^2=k^2`$，所以 $`k^2<0`$ 时也成立。

因此非零解条件

```math
\det(ik_\mu C^\mu+mI)=0
```

等价于

```math
(k^2+m^2)^2=0 \quad\Longleftrightarrow\quad k^2+m^2=0.
```

---

## 2. Majorana 方程化为 Klein–Gordon 方程

Majorana 方程：

```math
(C^\mu\partial_\mu+m)\phi=0.
```

用 $`(C^\nu\partial_\nu-m)`$ 左乘：

```math
(C^\nu\partial_\nu-m)(C^\mu\partial_\mu+m)\phi=0.
```

### 2.1 展开

```math
\begin{aligned} (C^\nu\partial_\nu-m)(C^\mu\partial_\mu+m)\phi ={}&C^\nu C^\mu\partial_\nu\partial_\mu\phi\\ &+mC^\nu\partial_\nu\phi -mC^\mu\partial_\mu\phi -m^2\phi. \end{aligned}
```

中间两项是同一个哑指标表达式：

```math
mC^\nu\partial_\nu\phi-mC^\mu\partial_\mu\phi=0
```

（把第二项的哑指标 $`\mu`$ 改名为 $`\nu`$ 即可看出）。

**化简理由**：$`C^\mu`$ 是常数矩阵，和 $`\partial_\mu`$ 对易；两项的系数相同、符号相反，所以交叉项抵消。如果 $`C^\mu`$ 依赖时空坐标，这一步就不成立。

于是

```math
(C^\nu C^\mu\partial_\nu\partial_\mu-m^2)\phi=0.
```

### 2.2 对称化

因为 $`\partial_\nu\partial_\mu=\partial_\mu\partial_\nu`$，

```math
C^\nu C^\mu\partial_\nu\partial_\mu =C^\nu C^\mu\partial_\mu\partial_\nu.
```

把右边的哑指标 $`\mu\leftrightarrow\nu`$ 互换：

```math
C^\nu C^\mu\partial_\nu\partial_\mu =C^\mu C^\nu\partial_\nu\partial_\mu.
```

两式平均：

```math
C^\nu C^\mu\partial_\nu\partial_\mu =\frac12\left(C^\nu C^\mu+C^\mu C^\nu\right)\partial_\nu\partial_\mu =\frac12\{C^\mu,C^\nu\}\partial_\mu\partial_\nu.
```

**化简理由**：$`\partial_\mu\partial_\nu`$ 对称，所以 $`C^\nu C^\mu`$ 的反对称部分自动消失；可以把它替换成对称化的 $`\frac12\{C^\mu,C^\nu\}`$。

代入 Clifford 代数：

```math
\frac12\{C^\mu,C^\nu\}\partial_\mu\partial_\nu =\eta^{\mu\nu}\partial_\mu\partial_\nu =\partial^2.
```

因此

```math
(\partial^2-m^2)\phi=0.
```

在 $`-+++`$ 下，

```math
\partial^2=-\partial_t^2+\nabla^2,
```

所以

```math
(\partial_t^2-\nabla^2+m^2)\phi=0.
```

---

## 3. 洛伦兹变换与协变条件

### 3.1 变换规则

Majorana 场：

```math
\phi'(x)=D(\Lambda)\phi(\Lambda^{-1}x).
```

令

```math
y=\Lambda^{-1}x, \qquad x=\Lambda y.
```

### 3.2 链式法则

由 $`x^\mu=\Lambda^\mu{}_\nu y^\nu`$，

```math
\frac{\partial x^\mu}{\partial y^\nu}=\Lambda^\mu{}_\nu.
```

因此

```math
\frac{\partial}{\partial y^\nu} =\frac{\partial x^\mu}{\partial y^\nu} \frac{\partial}{\partial x^\mu} =\Lambda^\mu{}_\nu \frac{\partial}{\partial x^\mu}.
```

两边用 $`(\Lambda^{-1})^\nu{}_\rho`$ 缩并（$`\rho`$ 为自由指标）：

```math
(\Lambda^{-1})^\nu{}_\rho \frac{\partial}{\partial y^\nu} =(\Lambda^{-1})^\nu{}_\rho\Lambda^\mu{}_\nu \frac{\partial}{\partial x^\mu} =\delta^\mu{}_\rho \frac{\partial}{\partial x^\mu} =\frac{\partial}{\partial x^\rho}.
```

把自由指标 $`\rho`$ 改名为 $`\mu`$：

```math
\frac{\partial}{\partial x^\mu} =(\Lambda^{-1})^\nu{}_\mu \frac{\partial}{\partial y^\nu}.
```

### 3.3 代入场方程

```math
\begin{aligned} (C^\mu\partial_\mu+m)\phi'(x) &=(C^\mu\partial_\mu+m)D(\Lambda)\phi(y)\\ &=C^\mu(\Lambda^{-1})^\nu{}_\mu\partial_\nu D(\Lambda)\phi(y) +mD(\Lambda)\phi(y). \end{aligned}
```

因为 $`C^\mu`$、$`D(\Lambda)`$ 都是常数矩阵，$`\partial_\nu`$ 只作用在 $`\phi(y)`$ 上，所以可以把 $`D(\Lambda)`$ 提到左边：

```math
C^\mu D(\Lambda) =D(\Lambda)\left[D^{-1}(\Lambda)C^\mu D(\Lambda)\right].
```

于是

```math
\begin{aligned} &(C^\mu\partial_\mu+m)\phi'(x)\\ &\quad =D(\Lambda)\left[ (\Lambda^{-1})^\nu{}_\mu D^{-1}(\Lambda)C^\mu D(\Lambda) \frac{\partial}{\partial y^\nu} +m \right]\phi(y). \end{aligned}
```

**化简理由**：$`D`$ 是常数矩阵，$`\partial_\nu`$ 不作用在 $`D`$ 上；插入 $`D^{-1}D=I`$ 只是为了把 $`D`$ 统一提到最左边。

### 3.4 要求括号回到 $`C^\nu\partial_\nu+m`$

如果

```math
(\Lambda^{-1})^\nu{}_\mu D^{-1}(\Lambda)C^\mu D(\Lambda) =C^\nu,
```

那么方括号就是 $`C^\nu\partial_\nu+m`$，从而

```math
(C^\mu\partial_\mu+m)\phi'(x) =D(\Lambda)(C^\nu\partial_\nu+m)\phi(y)=0.
```

用 $`\Lambda^\rho{}_\nu`$ 乘上式：

```math
\Lambda^\rho{}_\nu(\Lambda^{-1})^\nu{}_\mu D^{-1}C^\mu D =\Lambda^\rho{}_\nu C^\nu.
```

因为

```math
\Lambda^\rho{}_\nu(\Lambda^{-1})^\nu{}_\mu =\delta^\rho{}_\mu,
```

得到

```math
\boxed{D^{-1}(\Lambda)C^\rho D(\Lambda) =\Lambda^\rho{}_\nu C^\nu.}
```

这就是主笔记中的协变条件。

---

## 4. 无穷小生成元 $`S^{\mu\nu}`$

### 4.1 展开 $`D^{-1}C^\mu D`$

把

```math
D=I+\frac{i}{2}\theta_{\rho\sigma}S^{\rho\sigma}+O(\theta^2), \qquad D^{-1}=I-\frac{i}{2}\theta_{\rho\sigma}S^{\rho\sigma}+O(\theta^2)
```

代入：

```math
\begin{aligned} D^{-1}C^\mu D &=\left(I-\frac{i}{2}\theta S\right)C^\mu \left(I+\frac{i}{2}\theta S\right)+O(\theta^2)\\ &=C^\mu+\frac{i}{2}\theta_{\rho\sigma} \left(C^\mu S^{\rho\sigma}-S^{\rho\sigma}C^\mu\right)+O(\theta^2)\\ &=C^\mu+\frac{i}{2}\theta_{\rho\sigma} [C^\mu,S^{\rho\sigma}]+O(\theta^2). \end{aligned}
```

**化简理由**：只保留 $`\theta`$ 的一阶项；$`O(\theta^2)`$ 在无穷小变换中忽略。

### 4.2 展开 $`\Lambda^\mu{}_\nu C^\nu`$

```math
\Lambda^\mu{}_\nu C^\nu =C^\mu+\theta^\mu{}_\nu C^\nu.
```

把 $`\theta^\mu{}_\nu`$ 写成 $`\eta^{\mu\rho}\theta_{\rho\nu}`$：

```math
\theta^\mu{}_\nu C^\nu =\eta^{\mu\rho}\theta_{\rho\nu}C^\nu =\theta_{\rho\nu}\eta^{\mu\rho}C^\nu.
```

因为 $`\theta_{\rho\nu}`$ 反对称，只有 $`\eta^{\mu\rho}C^\nu`$ 的反对称部分有贡献：

```math
\begin{aligned} \theta_{\rho\nu}\eta^{\mu\rho}C^\nu &=\theta_{\rho\nu}\frac12 \left(\eta^{\mu\rho}C^\nu-\eta^{\mu\nu}C^\rho\right)\\ &=\frac12\theta_{\rho\sigma} \left(\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho\right). \end{aligned}
```

**化简理由**：$`\theta`$ 反对称，所以可以把系数 $`\eta^{\mu\rho}C^\nu`$ 直接反对称化；第二步只是把哑指标 $`\nu`$ 改名为 $`\sigma`$。

于是

```math
\Lambda^\mu{}_\nu C^\nu =C^\mu+\frac12\theta_{\rho\sigma} \left(\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho\right).
```

### 4.3 比较系数

把 4.1 与 4.2 代入协变条件，比较 $`\theta_{\rho\sigma}`$ 的系数：

```math
\frac{i}{2}[C^\mu,S^{\rho\sigma}] =\frac12\left(\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho\right).
```

两边乘 $`2`$：

```math
i[C^\mu,S^{\rho\sigma}] =\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho.
```

即

```math
\boxed{[C^\mu,iS^{\rho\sigma}] =\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho.}
```

**化简理由**：$`\theta_{\rho\sigma}`$ 任意，所以等式两边 $`\theta`$ 的系数必须相等。

### 4.4 解出 $`S^{\mu\nu}`$

先验证

```math
S^{\mu\nu}=-\frac{i}{4}[C^\mu,C^\nu]
```

满足上式。需要计算

```math
[C^\mu,[C^\rho,C^\sigma]].
```

展开：

```math
[C^\mu,[C^\rho,C^\sigma]] =C^\mu C^\rho C^\sigma -C^\mu C^\sigma C^\rho -C^\rho C^\sigma C^\mu +C^\sigma C^\rho C^\mu.
```

利用 $`C^\mu C^\rho=2\eta^{\mu\rho}I-C^\rho C^\mu`$，把第一个因子逐个向右移动。先处理含 $`C^\mu C^\rho`$ 与 $`C^\mu C^\sigma`$ 的项：

```math
\begin{aligned} [C^\mu,[C^\rho,C^\sigma]] ={}&2\eta^{\mu\rho}C^\sigma -2\eta^{\mu\sigma}C^\rho\\ &-C^\rho C^\mu C^\sigma +C^\sigma C^\mu C^\rho -C^\rho C^\sigma C^\mu +C^\sigma C^\rho C^\mu. \end{aligned}
```

再用 $`C^\mu C^\sigma=2\eta^{\mu\sigma}I-C^\sigma C^\mu`$ 处理 $`-C^\rho C^\mu C^\sigma`$：

```math
-C^\rho C^\mu C^\sigma =-2\eta^{\mu\sigma}C^\rho +C^\rho C^\sigma C^\mu.
```

代回，$`-C^\rho C^\sigma C^\mu`$ 与 $`+C^\rho C^\sigma C^\mu`$ 抵消，剩下

```math
2\eta^{\mu\rho}C^\sigma -4\eta^{\mu\sigma}C^\rho +C^\sigma C^\mu C^\rho +C^\sigma C^\rho C^\mu.
```

最后用 $`C^\sigma C^\mu C^\rho =2\eta^{\mu\rho}C^\sigma -C^\sigma C^\rho C^\mu`$：

```math
\begin{aligned} [C^\mu,[C^\rho,C^\sigma]] &=2\eta^{\mu\rho}C^\sigma -4\eta^{\mu\sigma}C^\rho +2\eta^{\mu\rho}C^\sigma\\ &=4\left(\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho\right). \end{aligned}
```

**化简理由**：所有含三个 $`C`$ 的项最终两两抵消，只剩含一个 $`C`$ 的项。这是 Clifford 代数“把 $`C^\mu C^\rho`$ 换成 $`2\eta^{\mu\rho}-C^\rho C^\mu`$”的直接结果。

因此

```math
\begin{aligned} [C^\mu,iS^{\rho\sigma}] &=\left[C^\mu,\frac14[C^\rho,C^\sigma]\right]\\ &=\frac14\cdot4\left(\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho\right)\\ &=\eta^{\mu\rho}C^\sigma-\eta^{\mu\sigma}C^\rho. \end{aligned}
```

所以 $`S^{\mu\nu}=-\frac{i}{4}[C^\mu,C^\nu]`$ 确实是解。

### 4.5 为什么可以取迹为零

若 $`S`$ 与 $`S'`$ 都满足 4.3 的方程，则

```math
[C^\mu,S^{\rho\sigma}-S'^{\rho\sigma}]=0.
```

因为 $`C^\mu`$ 的表示不可约，由 Schur 引理，

```math
S^{\rho\sigma}-S'^{\rho\sigma}=bI.
```

取迹：

```math
\operatorname{tr}(S^{\rho\sigma}-S'^{\rho\sigma}) =b\operatorname{tr}I=4b.
```

若要求 $`\operatorname{tr}S^{\rho\sigma}=0`$（同理 $`\operatorname{tr}S'^{\rho\sigma}=0`$），则 $`b=0`$。

**化简理由**：Schur 引理把“与所有 $`C^\mu`$ 对易的矩阵”限制为常数矩阵；迹条件用来固定这个常数。若不取迹为零，$`S`$ 可以加上 $`bI`$，但它只改变 $`D`$ 的整体相位，不改变物理。

---

## 5. Lorentz 代数

由 4.3 与 $`S^{\mu\nu}=-\frac{i}{4}[C^\mu,C^\nu]`$，先求 $`S`$ 与 $`C`$ 的对易子。4.3 给出

```math
[C^\rho,S^{\mu\nu}] =-i\left(\eta^{\rho\mu}C^\nu-\eta^{\rho\nu}C^\mu\right),
```

所以

```math
[S^{\mu\nu},C^\rho] =+i\left(\eta^{\rho\mu}C^\nu-\eta^{\rho\nu}C^\mu\right).
```

现在用 Jacobi 恒等式：

```math
[S^{\mu\nu},[C^\rho,C^\sigma]] =[[S^{\mu\nu},C^\rho],C^\sigma] +[C^\rho,[S^{\mu\nu},C^\sigma]].
```

代入上面的对易子：

```math
\begin{aligned} [S^{\mu\nu},[C^\rho,C^\sigma]] ={}&i\eta^{\rho\mu}[C^\nu,C^\sigma] -i\eta^{\rho\nu}[C^\mu,C^\sigma]\\ &+i\eta^{\sigma\mu}[C^\rho,C^\nu] -i\eta^{\sigma\nu}[C^\rho,C^\mu]. \end{aligned}
```

再用

```math
[C^a,C^b]=4iS^{ab}
```

（因为 $`S^{ab}=-\frac{i}{4}[C^a,C^b]`$），得到

```math
\begin{aligned} [S^{\mu\nu},4iS^{\rho\sigma}] ={}&i\left( 4i\eta^{\rho\mu}S^{\nu\sigma} -4i\eta^{\rho\nu}S^{\mu\sigma} +4i\eta^{\sigma\mu}S^{\rho\nu} -4i\eta^{\sigma\nu}S^{\rho\mu} \right). \end{aligned}
```

左边是 $`4i[S^{\mu\nu},S^{\rho\sigma}]`$，右边整体是 $`-4`$ 乘方括号。两边除以 $`4i`$：

```math
\begin{aligned} [S^{\mu\nu},S^{\rho\sigma}] =i\big(&\eta^{\rho\mu}S^{\nu\sigma} -\eta^{\rho\nu}S^{\mu\sigma}\\ &+\eta^{\sigma\mu}S^{\rho\nu} -\eta^{\sigma\nu}S^{\rho\mu}\big). \end{aligned}
```

用 $`S^{\rho\nu}=-S^{\nu\rho}`$、$`S^{\rho\mu}=-S^{\mu\rho}`$ 改写：

```math
\boxed{ [S^{\mu\nu},S^{\rho\sigma}] =i\left( \eta^{\mu\rho}S^{\nu\sigma} -\eta^{\nu\rho}S^{\mu\sigma} -\eta^{\mu\sigma}S^{\nu\rho} +\eta^{\nu\sigma}S^{\mu\rho} \right). }
```

**化简理由**：Jacobi 恒等式把“双重对易子”拆成两个“单重对易子”；再用 $`[C,C]=4iS`$ 把 $`C`$ 的对易子换回 $`S`$。这一步不需要再展开 $`C`$ 的三次项，因为 4.4 节已经给出了 $`S`$ 与 $`C`$ 的对易子。

---

## 6. $`S^{12}`$ 与 $`O_1,O_2`$

### 6.1 显式计算 $`S^{12}`$

```math
S^{12}=-\frac{i}{4}[C^1,C^2] =-\frac{i}{4}\left(C^1C^2-C^2C^1\right).
```

先算两个乘积：

```math
C^1C^2= \begin{pmatrix} 0&1&0&0\\ -1&0&0&0\\ 0&0&0&-1\\ 0&0&1&0 \end{pmatrix},
```

```math
C^2C^1= \begin{pmatrix} 0&-1&0&0\\ 1&0&0&0\\ 0&0&0&1\\ 0&0&-1&0 \end{pmatrix}.
```

相减：

```math
C^1C^2-C^2C^1= \begin{pmatrix} 0&2&0&0\\ -2&0&0&0\\ 0&0&0&-2\\ 0&0&2&0 \end{pmatrix}.
```

乘 $`-i/4`$：

```math
S^{12}= \begin{pmatrix} 0&-\frac{i}{2}&0&0\\ \frac{i}{2}&0&0&0\\ 0&0&0&\frac{i}{2}\\ 0&0&-\frac{i}{2}&0 \end{pmatrix}.
```

**化简理由**：$`C^2`$ 是对角矩阵。右乘 $`C^2`$ 按列缩放 $`C^1`$，左乘 $`C^2`$ 按行缩放 $`C^1`$；所以两个乘积都可以逐行、逐列读出，不必做完整的矩阵乘法。

### 6.2 $`S^{12}`$ 在 $`O_1,O_2`$ 上的作用

定义

```math
u_1=e_1+ie_2= \begin{pmatrix}1\\i\\0\\0\end{pmatrix}, \qquad u_2=e_3+ie_4= \begin{pmatrix}0\\0\\1\\i\end{pmatrix}.
```

直接乘：

```math
S^{12}u_1 = \begin{pmatrix} -\frac{i}{2}\cdot i\\ \frac{i}{2}\cdot1\\ 0\\ 0 \end{pmatrix} = \begin{pmatrix} \frac12\\ \frac{i}{2}\\ 0\\ 0 \end{pmatrix} =+\frac12u_1,
```

```math
S^{12}u_2 = \begin{pmatrix} 0\\ 0\\ \frac{i}{2}\cdot i\\ -\frac{i}{2}\cdot1 \end{pmatrix} = \begin{pmatrix} 0\\ 0\\ -\frac12\\ -\frac{i}{2} \end{pmatrix} =-\frac12u_2.
```

因此

```math
S^{12}(e_1+ie_2)=+\frac12(e_1+ie_2), \qquad S^{12}(e_3+ie_4)=-\frac12(e_3+ie_4).
```

**化简理由**：$`u_1,u_2`$ 是 $`S^{12}`$ 的本征向量；在这组复基下，$`S^{12}`$ 是对角的 $`\operatorname{diag}(+\frac12,-\frac12)`$，即 $`\frac12\sigma_3`$。

### 6.3 从 $`S^{12}`$ 到 $`S^{ij}`$

在 $`(u_1,u_2)`$ 基下，

```math
S^{12}=\frac12\sigma_3.
```

由三维旋转协变性（或直接计算 $`S^{23},S^{31}`$），

```math
S^{23}=\frac12\sigma_1, \qquad S^{31}=\frac12\sigma_2.
```

统一写成

```math
S^{ij}=\frac12\epsilon^{ijk}\sigma_k.
```

**化简理由**：$`\sigma_1,\sigma_2,\sigma_3`$ 是 $`SU(2)`$ 的三个生成元；$`S^{23},S^{31},S^{12}`$ 分别对应绕 $`x,y,z`$ 轴的旋转，所以只需把 $`\sigma_1,\sigma_2,\sigma_3`$ 按 $`x,y,z`$ 配对。

### 6.4 $`S^{i0}`$ 与 boost

显式计算 $`S^{10}`$：

```math
S^{10}= \frac{i}{2} \begin{pmatrix} 0&0&1&0\\ 0&0&0&1\\ 1&0&0&0\\ 0&1&0&0 \end{pmatrix}.
```

作用在 $`u_1,u_2`$ 上：

```math
S^{10}u_1=+\frac{i}{2}u_2, \qquad S^{10}u_2=+\frac{i}{2}u_1.
```

因此

```math
S^{10}=\frac{i}{2}\sigma_1
```

在 $`(u_1,u_2)`$ 基下。同理，

```math
S^{20}=\frac{i}{2}\sigma_2, \qquad S^{30}=\frac{i}{2}\sigma_3.
```

统一写成

```math
S^{i0}=\frac{i}{2}\sigma_i, \qquad S^{ij}=\frac12\epsilon^{ijk}\sigma_k.
```

**化简理由**：$`S^{10}`$ 的矩阵在 $`(u_1,u_2)`$ 基下正好是 $`\sigma_1`$ 的 $`\frac{i}{2}`$ 倍；$`S^{20},S^{30}`$ 由三维旋转协变性（它把 $`x,y,z`$ 循环置换）得到。

---

## 7. 场算符与生成元的对易子

### 7.1 展开两边

场在 Hilbert 空间上的变换：

```math
U(\Lambda)^{-1}\phi_a(x)U(\Lambda) =D_{ab}(\Lambda)\phi_b(\Lambda^{-1}x).
```

取无穷小：

```math
U=I+\frac{i}{2}\theta_{\mu\nu}M^{\mu\nu}, \qquad U^{-1}=I-\frac{i}{2}\theta_{\mu\nu}M^{\mu\nu},
```

```math
D_{ab}=\delta_{ab}+\frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}_{ab}, \qquad \Lambda^{-1}x=x-\theta x,
```

即

```math
(\Lambda^{-1}x)^\mu=x^\mu-\theta^\mu{}_\nu x^\nu.
```

**左边**：

```math
\begin{aligned} U^{-1}\phi_a U &=\left(I-\frac{i}{2}\theta M\right)\phi_a \left(I+\frac{i}{2}\theta M\right)\\ &=\phi_a+\frac{i}{2}\theta_{\mu\nu}[\phi_a,M^{\mu\nu}] +O(\theta^2). \end{aligned}
```

**化简理由**：$`(1-A)\phi(1+A)=\phi+[\phi,A]+O(A^2)`$，其中 $`A=\frac{i}{2}\theta M`$；只保留 $`\theta`$ 的一阶项。

**右边**：

```math
\begin{aligned} &D_{ab}\phi_b(x-\theta x)\\ &\quad=\left(\delta_{ab}+\frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}_{ab}\right) \left(\phi_b(x)-\theta^\mu{}_\nu x^\nu\partial_\mu\phi_b(x)\right)+O(\theta^2)\\ &\quad=\phi_a+\frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}_{ab}\phi_b -\theta^\mu{}_\nu x^\nu\partial_\mu\phi_a+O(\theta^2). \end{aligned}
```

**化简理由**：Taylor 展开只保留一阶；$`S^{\mu\nu}_{ab}`$ 与 $`\theta`$ 的乘积已经是一阶，所以它乘 $`\theta\partial\phi`$ 是二阶，忽略。

### 7.2 把 $`-\theta^\mu{}_\nu x^\nu\partial_\mu`$ 写成 $`\theta_{\mu\nu}`$ 形式

这是最关键的一步。利用 $`\theta^\mu{}_\nu=\eta^{\mu\rho}\theta_{\rho\nu}`$：

```math
-\theta^\mu{}_\nu x^\nu\partial_\mu =-\theta_{\rho\nu}\eta^{\mu\rho}x^\nu\partial_\mu.
```

因为 $`\theta_{\rho\nu}`$ 反对称，只有系数 $`\eta^{\mu\rho}x^\nu\partial_\mu`$ 的反对称部分有贡献：

```math
\begin{aligned} -\theta_{\rho\nu}\eta^{\mu\rho}x^\nu\partial_\mu &=\theta_{\rho\nu}\frac12 \left(-\eta^{\mu\rho}x^\nu\partial_\mu +\eta^{\mu\nu}x^\rho\partial_\mu\right)\\ &=\frac12\theta_{\mu\nu} \left(-x^\nu\partial^\mu+x^\mu\partial^\nu\right)\\ &=\frac12\theta_{\mu\nu} \left(x^\mu\partial^\nu-x^\nu\partial^\mu\right). \end{aligned}
```

**化简理由**：$`\theta`$ 反对称，所以可以把系数直接反对称化；第二步把 $`\eta^{\mu\rho}\partial_\mu`$ 识别为 $`\partial^\rho`$，再重新命名哑指标。

### 7.3 比较系数

把左右两边代回：

```math
\frac{i}{2}\theta_{\mu\nu}[\phi_a,M^{\mu\nu}] = \frac{i}{2}\theta_{\mu\nu}S^{\mu\nu}_{ab}\phi_b +\frac12\theta_{\mu\nu} \left(x^\mu\partial^\nu-x^\nu\partial^\mu\right)\phi_a.
```

因为 $`\theta_{\mu\nu}`$ 任意，比较系数：

```math
\frac{i}{2}[\phi_a,M^{\mu\nu}] = \frac{i}{2}S^{\mu\nu}_{ab}\phi_b +\frac12\left(x^\mu\partial^\nu-x^\nu\partial^\mu\right)\phi_a.
```

两边乘 $`2/i`$：

```math
\boxed{ [\phi_a(x),M^{\mu\nu}] =\frac1i\left(x^\mu\partial^\nu-x^\nu\partial^\mu\right)\phi_a(x) +S^{\mu\nu}_{ab}\phi_b(x). }
```

**化简理由**：逐项除以 $`\frac{i}{2}`$：$`S`$ 项给出 $`S^{\mu\nu}\phi`$，轨道项给出 $`\frac{1/2}{i/2}=\frac1i`$，所以变成 $`\frac1i(x^\mu\partial^\nu-x^\nu\partial^\mu)\phi`$。

### 7.4 对 $`J_3`$

取 $`M^{12}=J_3`$：

```math
[\phi_a,J_3] =\frac1i\left(x^1\partial^2-x^2\partial^1\right)\phi_a +S^{12}_{ab}\phi_b.
```

---

## 8. $`O_1,O_2`$ 与自旋 $`1/2`$

### 8.1 轨道项是全导数

定义

```math
O_1(t)=\int d^3x\,(\phi_1+i\phi_2), \qquad O_2(t)=\int d^3x\,(\phi_3+i\phi_4).
```

对 $`O_1`$ 取对易子：

```math
[O_1,J_3] =\int d^3x\left[ \frac1i\left(x^1\partial^2-x^2\partial^1\right)(\phi_1+i\phi_2) +S^{12}_{ab}\phi_b \right].
```

轨道项可以写成全导数：

```math
x^1\partial^2 f-x^2\partial^1 f =\partial^2(x^1f)-\partial^1(x^2f).
```

因此

```math
\int d^3x\left(x^1\partial^2-x^2\partial^1\right)f =\int d^3x\left[\partial^2(x^1f)-\partial^1(x^2f)\right]=0,
```

假设场在空间无穷远足够快衰减。

**化简理由**：全导数的空间积分由无穷远边界项决定；局域场在无穷远衰减，所以边界项为零。

于是

```math
[O_1,J_3]=\int d^3x\,S^{12}_{ab}\phi_b =S^{12}O_1.
```

同理

```math
[O_2,J_3]=S^{12}O_2.
```

### 8.2 代入 $`S^{12}`$ 的本征值

由 6.2 节，

```math
S^{12}O_1=+\frac12O_1, \qquad S^{12}O_2=-\frac12O_2.
```

因此

```math
[O_1,J_3]=+\frac12O_1, \qquad [O_2,J_3]=-\frac12O_2.
```

交换对易子顺序会多一个负号：

```math
\boxed{ [J_3,O_1]=-\frac12O_1, \qquad [J_3,O_2]=+\frac12O_2. }
```

**化简理由**：$`[A,B]=-[B,A]`$；不要把 $`[O_i,J_3]`$ 与 $`[J_3,O_i]`$ 的符号混淆。原稿第二个式子写成 $`-1/2`$，但由 $`S^{12}O_2=-\frac12O_2`$ 和 $`[J_3,O_2]=-[O_2,J_3]`$，应为 $`+1/2`$。

### 8.3 态上的作用

若

```math
J_3|s\rangle=s|s\rangle,
```

则

```math
J_3(O_1|s\rangle) =O_1J_3|s\rangle+[J_3,O_1]|s\rangle =\left(s-\frac12\right)O_1|s\rangle,
```

```math
J_3(O_2|s\rangle) =O_2J_3|s\rangle+[J_3,O_2]|s\rangle =\left(s+\frac12\right)O_2|s\rangle.
```

所以 $`O_1`$ 降低 $`J_3`$ 半个单位，$`O_2`$ 升高半个单位。

### 8.4 Casimir

在 $`(O_1,O_2)`$ 这组基上，三个旋转生成元是

```math
S^{23}=\frac12\sigma_1, \qquad S^{31}=\frac12\sigma_2, \qquad S^{12}=\frac12\sigma_3.
```

因此

```math
\begin{aligned} (S^{23})^2+(S^{31})^2+(S^{12})^2 &=\frac14\left(\sigma_1^2+\sigma_2^2+\sigma_3^2\right)\\ &=\frac14\cdot3I\\ &=\frac34I. \end{aligned}
```

**化简理由**：Pauli 矩阵满足 $`\sigma_i^2=I`$；三项相加给出 $`3I`$。这正是自旋 $`1/2`$ 的 Casimir 值 $`\frac12(\frac12+1)=\frac34`$。

若 $`|s\rangle`$ 被所有 $`J_i`$ 湮灭，则

```math
J_i(O_1|s\rangle)=[J_i,O_1]|s\rangle,
```

所以 $`O_1|s\rangle,O_2|s\rangle`$ 按同一个二维表示变换；其 Casimir 为 $`3/4`$，即自旋 $`1/2`$。

---

## 9. $`\psi_L,\psi_R`$ 与 $`S_R=-S_L^*`$

### 9.1 定义

```math
\psi_L= \begin{pmatrix} \phi_1+i\phi_2\\ \phi_3+i\phi_4 \end{pmatrix} = \begin{pmatrix} O_1\\ O_2 \end{pmatrix}, \qquad \psi_R=\psi_L^*.
```

### 9.2 左手生成元

由第 6 节：

```math
S_L^{12}=\frac12\sigma_3, \qquad S_L^{23}=\frac12\sigma_1, \qquad S_L^{31}=\frac12\sigma_2,
```

统一为

```math
S_L^{ij}=\frac12\epsilon^{ijk}\sigma_k.
```

Boost：

```math
S_L^{i0}=\frac{i}{2}\sigma_i.
```

### 9.3 右手生成元

由 $`\psi_R=\psi_L^*`$，

```math
U^{-1}\psi_RU =(U^{-1}\psi_LU)^* =D_L^*\psi_L^* =D_L^*\psi_R.
```

另一方面，

```math
U^{-1}\psi_RU=D_R\psi_R.
```

所以

```math
D_R=D_L^*.
```

把 $`D_L=I+\frac{i}{2}\theta S_L`$ 取复共轭：

```math
D_L^* =I-\frac{i}{2}\theta S_L^* =I+\frac{i}{2}\theta\left(-S_L^*\right).
```

与 $`D_R=I+\frac{i}{2}\theta S_R`$ 比较：

```math
\boxed{S_R^{\mu\nu}=-S_L^{\mu\nu*}.}
```

**化简理由**：$`\theta`$ 是实参数，复共轭只作用在 $`i`$ 与 $`S_L`$ 上；$`i^*=-i`$，所以多出一个负号。原稿写成 $`S_R=S_L^*`$，少了这个负号。

例如

```math
S_R^{12}=-S_L^{12*}=-\frac12\sigma_3, \qquad S_R^{10}=-S_L^{10*}=+\frac{i}{2}\sigma_1.
```

**化简理由**：$`\sigma_3`$ 是实矩阵，所以 $`S_L^{12*}=S_L^{12}`$，负号保留；$`S_L^{10}=\frac{i}{2}\sigma_1`$ 是纯虚的，复共轭变号，再乘外面的负号又变回正号。

---

## 10. 化简理由汇总

| 步骤 | 化简 | 理由 |
| --- | --- | --- |
| 无穷小展开 | 只保留 $`\theta`$ 一阶，丢掉 $`O(\theta^2)`$ | 无穷小变换的定义 |
| Majorana 方程乘 $`(C\partial-m)`$ | 交叉项 $`mC^\nu\partial_\nu-mC^\mu\partial_\mu`$ 抵消 | 哑指标改名，$`C^\mu`$ 常数 |
| $`C^\nu C^\mu\partial_\nu\partial_\mu`$ | 换成 $`\frac12\{C^\mu,C^\nu\}\partial_\mu\partial_\nu`$ | $`\partial_\mu\partial_\nu`$ 对称 |
| $`K^2`$ | $`k_\mu k_\nu C^\mu C^\nu\to k_\mu k_\nu\frac12\{C,C\}`$ | $`k_\mu k_\nu`$ 对称 |
| 行列式 | 用本征值 $`\pm s`$ 各两次 | $`K^2=k^2I`$，$`\operatorname{tr}K=0`$ |
| 协变条件 | 插入 $`D^{-1}D`$，把 $`D`$ 提到左边 | $`D`$ 是常数矩阵，$`\partial`$ 只作用在 $`\phi`$ |
| $`\theta^\mu{}_\nu C^\nu`$ | 把系数反对称化 | $`\theta`$ 反对称 |
| $`S`$ 的迹 | 取 $`\operatorname{tr}S=0`$ | 去掉 Schur 引理允许的 $`bI`$ |
| Lorentz 代数 | 用 Jacobi 恒等式拆双重对易子 | $`[A,[B,C]]=[[A,B],C]+[B,[A,C]]`$ |
| 轨道项 | 空间积分后为零 | 全导数 + 无穷远衰减 |
| $`O_i`$ 的 $`J_3`$ | 用 $`S^{12}`$ 的本征值 $`\pm\frac12`$ | $`u_1,u_2`$ 是 $`S^{12}`$ 的本征向量 |
| Casimir | $`\sigma_1^2+\sigma_2^2+\sigma_3^2=3I`$ | Pauli 矩阵平方为 $`I`$ |
| $`S_R`$ | $`S_R=-S_L^*`$ | $`D_R=D_L^*`$，$`i^*=-i`$ |

---

## 11. 一句话总结

主笔记中的每个“于是”都可以还原为三类操作：

1. **用对称性**：$`\theta`$ 反对称、$`\partial\partial`$ 对称、$`k k`$ 对称，所以只保留相应的对称/反对称部分；

2. **用 Clifford 代数**：把 $`C^\mu C^\nu`$ 换成 $`\eta^{\mu\nu}`$，把三次项消掉；

3. **用全导数/本征基**：空间积分扔掉全导数，$`S^{12}`$ 在 $`u_1,u_2`$ 上对角化。

把这三类操作代入，主笔记中跳过的中间步骤就都能补全。
