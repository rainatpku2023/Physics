# QFT 路径积分问答整理：奇数点函数、Wick 转动与编时乘积

说明：本文根据粘贴的问答内容整理，并补充了若干推导细节。为了方便放到语雀，行内公式统一用单对 <code>&#36;...&#36;</code>，块公式统一用 <code>&#36;&#36;...&#36;&#36;</code>。

## 0. 统一符号约定

本文尽量区分三类对象：

- $`\hat\varphi(x)`$：Minkowski 时空中的场算符。

- $`\varphi(x)`$：Minkowski 路径积分中的经典场变量。

- $`\phi(x_E)`$ 或 $`\phi(\tau,\vec x)`$：Wick 转动后的 Euclidean 路径积分变量。

场算符加 hat，经典路径积分变量不加 hat。路径积分中的 $`\varphi(x)`$ 或 $`\phi(x)`$ 是本征值变量，因此在被积函数中是普通数，不涉及算符对易问题。

若不特别说明，Minkowski 度规取 $`(+,-,-,-)`$，自由 Klein-Gordon 作用量写为

```math
S_M[\varphi]=\int d^4x\left[\frac12\partial_\mu\varphi\partial^\mu\varphi-\frac12m^2\varphi^2\right].
```

也就是

```math
S_M[\varphi]=\int dt\,d^3x\left[\frac12(\partial_t\varphi)^2-\frac12(\nabla\varphi)^2-\frac12m^2\varphi^2\right].
```

---

## 1. 为什么 Klein-Gordon 自由理论中奇数点关联函数为零？

### 1.1 问题

为什么在 Klein-Gordon 自由场论中，奇数个场算符的关联函数为零？请从路径积分角度解释。

### 1.2 核心回答

自由 Klein-Gordon 理论中奇数点函数为零，本质原因是自由作用量在场反射

```math
\varphi(x)\to-\varphi(x)
```

下不变，而奇数个场的插入在这个变换下变号。路径积分测度也在这个线性变换下保持不变，因此奇数点函数的分子等于自己的相反数，只能为零。

### 1.3 路径积分推导

考虑 $`N`$ 点编时关联函数：

```math
G_N(x_1,\ldots,x_N) =\langle0|T\{\hat\varphi(x_1)\cdots\hat\varphi(x_N)\}|0\rangle.
```

在路径积分表述中，算符期望值写成经典变量的泛函积分：

```math
G_N(x_1,\ldots,x_N) =\frac{\int D\varphi\,\varphi(x_1)\cdots\varphi(x_N)e^{iS_M[\varphi]}} {\int D\varphi\,e^{iS_M[\varphi]}}.
```

记分子为

```math
I_N=\int D\varphi\,\varphi(x_1)\cdots\varphi(x_N)e^{iS_M[\varphi]}.
```

自由 Klein-Gordon 作用量是 $`\varphi`$ 的二次型，因此有

```math
S_M[-\varphi]=S_M[\varphi].
```

路径积分测度在变量替换 $`\varphi\to-\varphi`$ 下也不变：

```math
D(-\varphi)=D\varphi.
```

于是

```math
\begin{aligned} I_N &=\int D(-\varphi)\,[-\varphi(x_1)]\cdots[-\varphi(x_N)]e^{iS_M[-\varphi]}\\ &=(-1)^N\int D\varphi\,\varphi(x_1)\cdots\varphi(x_N)e^{iS_M[\varphi]}\\ &=(-1)^N I_N. \end{aligned}
```

因此

```math
I_N=(-1)^N I_N.
```

若 $`N`$ 为奇数，则 $`(-1)^N=-1`$，所以

```math
I_N=-I_N \quad\Longrightarrow\quad 2I_N=0 \quad\Longrightarrow\quad I_N=0.
```

分母不为零，因此

```math
G_N(x_1,\ldots,x_N)=0, \qquad N\text{ 为奇数}.
```

### 1.4 从 $`Z_2`$ 对称性理解

这个结论也可以说成：自由标量场具有 $`Z_2`$ 场反射对称性

```math
\varphi\to-\varphi.
```

奇数个场的乘积是 $`Z_2`$ 奇的对象，真空和作用量都是 $`Z_2`$ 偶的对象，所以它的真空期望值必须为零。

这和普通积分中的结论完全类似。若 $`f(x)`$ 是偶函数，则

```math
\int_{-\infty}^{+\infty} dx\,x^{2n+1}f(x)=0.
```

路径积分只是把变量 $`x`$ 推广成了函数 $`\varphi(x)`$。

### 1.5 生成泛函角度

自由场的生成泛函为

```math
Z[J]=\int D\varphi\,\exp\left(iS_M[\varphi]+i\int d^4x\,J(x)\varphi(x)\right).
```

对自由高斯理论，归一化生成泛函可写成

```math
\frac{Z[J]}{Z[0]} =\exp\left[-\frac{i}{2}\int d^4x\,d^4y\,J(x)\Delta_F(x-y)J(y)\right],
```

其中 $`\Delta_F`$ 是 Feynman propagator。这个表达式只含有 $`J`$ 的二次型，因此展开后只含 $`J`$ 的偶数次幂。

$`N`$ 点函数由对源的 $`N`$ 次泛函微分给出：

```math
G_N(x_1,\ldots,x_N) =\frac{1}{Z[0]}\frac{1}{i^N} \left.\frac{\delta^N Z[J]}{\delta J(x_1)\cdots\delta J(x_N)}\right|_{J=0}.
```

因为 $`Z[J]`$ 是 $`J`$ 的偶函数，对它求奇数次导数后再令 $`J=0`$，结果必然为零。这和上面的 $`\varphi\to-\varphi`$ 证明是同一件事的两种表述。

### 1.6 补充：什么时候奇数点函数可能不为零？

奇数点函数为零依赖于 $`\varphi\to-\varphi`$ 对称性。如果理论中加入破坏该对称性的项，例如

```math
\mathcal L_{\text{int}}\sim g\varphi^3
```

或者背景真空本身不满足 $`\langle\hat\varphi\rangle=0`$，那么奇数点函数一般不再为零。

例如若存在非零的一点函数

```math
\langle0|\hat\varphi(x)|0\rangle\ne0,
```

则奇数点函数也可能出现非零贡献。自由 Klein-Gordon 理论中的结论成立，是因为作用量、测度和真空都保持 $`Z_2`$ 对称。

---

## 2. 量子场论的路径积分量子化是否必须经过 $`\tau=it`$？

### 2.1 问题

量子场论用路径积分实现量子化，是否必须经过 $`\tau=it`$ 的变换？还是说这个只是借助热力学系综，让形式更直观？

### 2.2 核心回答

不必须。实时间 Minkowski 路径积分本身就是量子力学和量子场论的基本表述之一：

```math
Z=\int D\varphi\,e^{iS_M[\varphi]/\hbar}.
```

Wick 转动不是量子化的必要前提，而是一个非常重要的数学和计算工具。它把振荡因子 $`e^{iS_M/\hbar}`$ 变成衰减因子 $`e^{-S_E/\hbar}`$，使路径积分更接近普通高斯积分或统计力学配分函数。

### 2.3 为什么理论上不必须？

量子力学的基本演化算符是

```math
U(t_f,t_i)=e^{-i\hat H(t_f-t_i)/\hbar}.
```

路径积分可以直接从这个实时间演化算符通过时间切片推出：

```math
\langle q_f|e^{-i\hat H(t_f-t_i)/\hbar}|q_i\rangle =\int_{q(t_i)=q_i}^{q(t_f)=q_f}Dq\,e^{iS[q]/\hbar}.
```

场论中只是把 $`q(t)`$ 推广为 $`\varphi(t,\vec x)`$。所以从定义量子理论的角度，实时间路径积分已经包含了完整的量子演化信息。

### 2.4 为什么实际计算中经常 Wick 转动？

实时间路径积分的主要困难是指数因子

```math
e^{iS_M/\hbar}
```

是纯相位。它不是正的，也不衰减，因此泛函积分高度振荡。在无穷维场构型空间中，这种积分很难严格定义，也很难数值计算。

Wick 转动取

```math
t=-i\tau,
```

在常见自由标量场中会使

```math
e^{iS_M[\varphi]/\hbar}\quad\longrightarrow\quad e^{-S_E[\phi]/\hbar}.
```

例如自由 Klein-Gordon 场的欧氏作用量为

```math
S_E[\phi]=\int d\tau\,d^3x\left[ \frac12(\partial_\tau\phi)^2 +\frac12(\nabla\phi)^2 +\frac12m^2\phi^2 \right].
```

这是正定的二次型，权重

```math
e^{-S_E[\phi]/\hbar}
```

像 Boltzmann 权重一样具有衰减性，因此更适合做高斯积分、微扰展开、重整化处理和格点数值模拟。

### 2.5 Wick 转动与热力学不是简单类比

热力学中的正则系综配分函数为

```math
Z(\beta)=\operatorname{Tr}e^{-\beta\hat H}.
```

量子力学中的时间演化算符为

```math
e^{-i\hat H t/\hbar}.
```

如果令

```math
t=-i\hbar\beta,
```

则形式上

```math
e^{-i\hat H t/\hbar}=e^{-\beta\hat H}.
```

这说明虚时间演化和热力学配分函数之间有真实的结构联系，而不仅仅是一个直观类比。

有限温场论中，欧氏时间方向长度为

```math
\beta=\frac{1}{k_B T}.
```

玻色场满足周期边界条件

```math
\phi(\tau+\beta,\vec x)=\phi(\tau,\vec x),
```

费米场满足反周期边界条件。这正是有限温量子场论和格点场论的重要基础。

### 2.6 小结

- 实时间路径积分是量子化的基本表述，不需要先做 Wick 转动。

- Wick 转动主要解决收敛性和计算问题，把振荡积分变成欧氏高斯型积分。

- Wick 转动也揭示了量子场论和统计力学之间的深层联系，尤其在有限温场论中不是单纯类比，而是直接对应。

---

## 3. 路径积分是否只适用于编时乘积？非编时乘积怎么办？

### 3.1 问题

路径积分方法是不是不局限于编时乘积？如果不是编时乘积会怎么样？

### 3.2 核心回答

标准 Feynman 路径积分天然计算编时乘积：

```math
\int D\varphi\,\varphi(x_1)\cdots\varphi(x_N)e^{iS[\varphi]} \quad\leftrightarrow\quad \langle0|T\{\hat\varphi(x_1)\cdots\hat\varphi(x_N)\}|0\rangle.
```

但路径积分方法本身不局限于编时乘积。若要计算非编时关联函数，需要改变时间轮廓，例如使用 Schwinger-Keldysh 闭合时间路径，或者为 OTOC 使用多重折返时间轮廓。

### 3.3 为什么标准路径积分天然给出编时乘积？

标准路径积分是从演化算符

```math
e^{-i\hat H(t_f-t_i)}
```

做时间切片得到的。时间从 $`t_i`$ 单调推进到 $`t_f`$。在这个过程中，较早时间的算符先出现，较晚时间的算符后出现；但在矩阵元中，后出现的算符会排在左边。因此最后得到的算符顺序就是：晚时间在左，早时间在右。

这正是编时乘积 $`T`$ 的定义。

### 3.4 如果要算非编时乘积，不能只是在标准路径积分里“乱放”变量

路径积分中的经典变量乘法是可交换的：

```math
\varphi(x_1)\varphi(x_2)=\varphi(x_2)\varphi(x_1).
```

所以如果只在普通单向时间轮廓上写

```math
\int D\varphi\,\varphi(x_1)\varphi(x_2)e^{iS[\varphi]},
```

它并不会区分你在纸面上先写 $`\varphi(x_1)`$ 还是先写 $`\varphi(x_2)`$。真正决定算符顺序的不是被积函数中普通数的书写顺序，而是路径积分背后的时间轮廓。

因此，非编时乘积必须通过更一般的时间轮廓来表达。

### 3.5 Schwinger-Keldysh 闭合时间轮廓

对于非平衡问题或 Wightman 函数，常用闭合时间路径，也叫 Schwinger-Keldysh formalism 或 CTP formalism。

时间轮廓包含两条分支：

1. 正向分支 $`+`$：时间从 $`-\infty`$ 演化到 $`+\infty`$。

2. 反向分支 $`-`$：时间从 $`+\infty`$ 折返回 $`-\infty`$。

相应地，场变量也复制为两份：

```math
\varphi_+(x),\qquad \varphi_-(x).
```

生成泛函的结构为

```math
Z[J_+,J_-] =\int D\varphi_+D\varphi_-\, \exp\left\{iS[\varphi_+]-iS[\varphi_-] +i\int d^4x\,[J_+(x)\varphi_+(x)-J_-(x)\varphi_-(x)]\right\}.
```

不同分支上的泛函微分可以产生不同类型的关联函数，包括：

```math
G^{++}(x,y)=-i\langle T\hat\varphi(x)\hat\varphi(y)\rangle,
```

```math
G^{--}(x,y)=-i\langle \tilde T\hat\varphi(x)\hat\varphi(y)\rangle,
```

```math
G^{-+}(x,y)=-i\langle \hat\varphi(x)\hat\varphi(y)\rangle,
```

```math
G^{+-}(x,y)=-i\langle \hat\varphi(y)\hat\varphi(x)\rangle.
```

其中 $`T`$ 是编时，$`\tilde T`$ 是反编时。这样，路径积分仍然有效，只是时间路径从单向直线变成了闭合轮廓。

### 3.6 OTOC 与多重时间轮廓

在量子混沌、黑洞物理等问题中，经常出现 out-of-time-order correlator，例如

```math
\langle \hat W^\dagger(t)\hat V^\dagger(0)\hat W(t)\hat V(0)\rangle.
```

这个关联函数的时间顺序是“前-后-前-后”交错的，单个闭合时间轮廓可能不够，需要使用多重折返的时间轮廓。路径积分仍然可用，只是必须给每个算符安排到合适的轮廓分支上。

### 3.7 小结

- 标准 Feynman 路径积分对应编时乘积。

- 路径积分方法本身不局限于编时乘积。

- 非编时乘积需要改变时间轮廓，而不是简单改变被积函数中经典变量的书写顺序。

- Schwinger-Keldysh 轮廓用于非平衡关联函数和 Wightman 函数，多重时间轮廓用于 OTOC 等更复杂的非时序函数。

---

## 4. 为什么标准路径积分自动对应编时乘积？详细证明

### 4.1 问题

标准路径积分在形式上天然且自动地对应算符的编时乘积。能否给出详细证明？

### 4.2 要证明的结论

先在一维量子力学中证明，场论只是把 $`q(t)`$ 换成 $`\varphi(t,\vec x)`$。

要证明：

```math
\int Dq\,q(t_1)\cdots q(t_N)e^{iS[q]/\hbar} =\langle q_f,t_f|T\{\hat q(t_1)\cdots\hat q(t_N)\}|q_i,t_i\rangle,
```

其中路径满足边界条件

```math
q(t_i)=q_i, \qquad q(t_f)=q_f.
```

更准确地说，上式左边代表含插入的路径积分，右边代表同一边界条件下的算符矩阵元。

### 4.3 无插入时的路径积分

从跃迁振幅出发：

```math
K(q_f,t_f;q_i,t_i) =\langle q_f|e^{-i\hat H(t_f-t_i)/\hbar}|q_i\rangle.
```

把时间区间切成 $`M`$ 份，令

```math
\epsilon=\frac{t_f-t_i}{M}, \qquad T_k=t_i+k\epsilon, \qquad q_0=q_i, \qquad q_M=q_f.
```

在每个时间片之间插入位置完备基

```math
\int dq_k\,|q_k\rangle\langle q_k|=1.
```

于是

```math
K(q_f,t_f;q_i,t_i) =\int\prod_{k=1}^{M-1}dq_k\, \prod_{k=1}^{M}\langle q_k|e^{-i\hat H\epsilon/\hbar}|q_{k-1}\rangle.
```

对小时间片求近似，并取连续极限，得到

```math
K(q_f,t_f;q_i,t_i)=\int Dq\,e^{iS[q]/\hbar}.
```

### 4.4 两点插入的证明

考虑两个时间 $`t_a,t_b`$，并假设

```math
t_i<t_a<t_b<t_f.
```

选择时间切片，使

```math
T_{k_a}=t_a, \qquad T_{k_b}=t_b, \qquad k_a<k_b.
```

含插入的离散路径积分为

```math
I_2=\lim_{M\to\infty}\int\prod_{k=1}^{M-1}dq_k\, q_{k_a}q_{k_b} \prod_{k=1}^{M}\langle q_k|e^{-i\hat H\epsilon/\hbar}|q_{k-1}\rangle.
```

关键是 $`q_{k_a}`$ 和 $`q_{k_b}`$ 是位置本征值。因为

```math
\hat q|q_k\rangle=q_k|q_k\rangle,
```

也有

```math
\langle q_k|\hat q=q_k\langle q_k|.
```

因此离散变量 $`q_k`$ 可以被还原成在对应时间切片上的位置算符 $`\hat q`$。

把中间所有完备基重新合并成演化算符，得到

```math
I_2 =\langle q_f|e^{-i\hat H(t_f-t_b)/\hbar}\hat q e^{-i\hat H(t_b-t_a)/\hbar}\hat q e^{-i\hat H(t_a-t_i)/\hbar}|q_i\rangle.
```

把它改写成 Heisenberg 绘景。Heisenberg 算符为

```math
\hat q(t)=e^{i\hat Ht/\hbar}\hat q e^{-i\hat Ht/\hbar}.
```

于是上式等价于

```math
I_2=\langle q_f,t_f|\hat q(t_b)\hat q(t_a)|q_i,t_i\rangle.
```

由于 $`t_b>t_a`$，晚时间算符 $`\hat q(t_b)`$ 自动排在左边。这就是编时顺序。

如果反过来 $`t_a>t_b`$，同样的推导会给出

```math
I_2=\langle q_f,t_f|\hat q(t_a)\hat q(t_b)|q_i,t_i\rangle.
```

因此统一写为

```math
\int Dq\,q(t_a)q(t_b)e^{iS[q]/\hbar} =\langle q_f,t_f|T\{\hat q(t_a)\hat q(t_b)\}|q_i,t_i\rangle.
```

### 4.5 推广到 $`N`$ 个插入

设有 $`N`$ 个时间 $`t_1,\ldots,t_N`$。令置换 $`\sigma`$ 使它们按时间递增排列：

```math
t_{\sigma(1)}<t_{\sigma(2)}<\cdots<t_{\sigma(N)}.
```

时间切片路径积分是沿时间方向从 $`t_i`$ 推进到 $`t_f`$ 的。较早的插入会先被放入演化链条中，最后在矩阵元中处于右侧；较晚的插入会后放入，最后处于左侧。于是

```math
\int Dq\,\prod_{j=1}^N q(t_j)e^{iS[q]/\hbar} =\langle q_f,t_f| \hat q(t_{\sigma(N)})\cdots\hat q(t_{\sigma(1)}) |q_i,t_i\rangle.
```

这正是

```math
\langle q_f,t_f|T\{\hat q(t_1)\cdots\hat q(t_N)\}|q_i,t_i\rangle.
```

### 4.6 物理直观

路径积分被积函数中的 $`q(t)`$ 是普通数，所以它们彼此可交换。但路径积分不是单纯的普通函数积分，而是从一串时间有序的演化算符中推导出来的。

真正决定算符顺序的是这串结构：

```math
\cdots e^{-i\hat H\epsilon}\,|q_k\rangle\langle q_k|\,e^{-i\hat H\epsilon}\cdots
```

当你把某个经典值 $`q_k`$ 还原为算符 $`\hat q`$ 时，它必须被放回它所在的时间切片。晚时间切片在矩阵元中自然靠左，早时间切片自然靠右。因此标准路径积分自动给出编时乘积。

---

## 5. 路径积分中的变量是 eigenvalue，所以不涉及 commutation ambiguity 吗？

### 5.1 问题

所以其实路径积分分子上插入的变量已经是经典变量，或者说是 eigenvalue，因此不涉及 commutation ambiguity，对吗？

### 5.2 核心回答

对。路径积分中插入的 $`q(t)`$ 或 $`\varphi(x)`$ 是本征值变量，不是算符。因此在被积函数层面，经典变量之间没有对易问题：

```math
q(t_1)q(t_2)=q(t_2)q(t_1),
```

```math
\varphi(x_1)\varphi(x_2)=\varphi(x_2)\varphi(x_1).
```

但这并不意味着算符非对易性消失了。它被编码在时间切片结构、演化算符顺序和可能的 operator ordering prescription 中。

### 5.3 为什么插入变量是本征值？

路径积分来自不断插入位置完备基：

```math
1=\int dq\,|q\rangle\langle q|.
```

位置算符作用在位置本征态上：

```math
\hat q|q\rangle=q|q\rangle.
```

因此在某个时间切片上，算符 $`\hat q`$ 被夹在位置本征态之间时，会变成本征值 $`q`$。场论同理，场本征态满足

```math
\hat\varphi(\vec x)|\varphi\rangle=\varphi(\vec x)|\varphi\rangle.
```

所以路径积分里出现的 $`\varphi(x)`$ 是场算符的本征值构型。

### 5.4 对易歧义去哪儿了？

虽然路径积分中的变量是普通数，但从经典 Hamiltonian 到量子算符 Hamiltonian 时，仍然可能存在排序歧义。

例如经典表达式

```math
pq
```

量子化后可以对应

```math
\hat p\hat q, \qquad \hat q\hat p, \qquad \frac12(\hat p\hat q+\hat q\hat p),
```

这些并不相同，因为

```math
[\hat q,\hat p]=i\hbar.
```

这种歧义在路径积分中通常表现为：离散化时某些函数到底取 $`q_k`$、$`q_{k-1}`$，还是中点

```math
\frac{q_k+q_{k-1}}{2}
```

的值。不同选择对应不同的 operator ordering prescription。例如中点 prescription 常与 Weyl ordering 有关。

### 5.5 为什么普通 Klein-Gordon 自由场没有这个麻烦？

自由 Klein-Gordon 理论的 Hamiltonian 是二次型，并且动量项和场变量项结构简单：

```math
H=\int d^3x\left[\frac12\Pi^2+\frac12(\nabla\varphi)^2+\frac12m^2\varphi^2\right].
```

这里没有复杂的 $`\Pi`$ 与 $`\varphi`$ 交叉非线性项，因此标准时间切片给出的路径积分和算符量子化之间没有额外排序歧义。

更复杂的理论，例如非线性 sigma model、曲空间量子力学、含有非平凡动量-坐标耦合的系统，可能需要认真处理测度、Jacobian、中点规则和额外量子修正项。

### 5.6 小结

- 路径积分中的插入变量是本征值或经典变量，不是算符。

- 因此被积函数中没有普通意义的 commutation ambiguity。

- 算符非对易性没有消失，而是体现在时间切片结构和算符排序规则中。

- 对自由 Klein-Gordon 场，Hamiltonian 结构简单，通常不会引入额外排序歧义。

---

## 6. 总结表

| 问题 | 核心结论 | 关键公式或机制 |
| --- | --- | --- |
| 奇数点函数为什么为零？ | 自由 KG 理论有 $`\varphi\to-\varphi`$ 对称性 | $`I_N=(-1)^N I_N`$ |
| 路径积分量子化必须 Wick 转动吗？ | 不必须，实时间路径积分本身成立 | $`e^{iS_M}\to e^{-S_E}`$ 是计算工具 |
| 路径积分是否只算编时乘积？ | 标准路径积分算编时乘积，广义路径积分可算非编时 | 改变时间轮廓，如 Schwinger-Keldysh |
| 为什么标准路径积分自动编时？ | 时间切片演化使晚时间算符排在左边 | $`T\{\hat q(t_1)\cdots\hat q(t_N)\}`$ |
| 路径积分变量是否有对易歧义？ | 插入变量是本征值，无直接对易歧义 | 排序问题隐藏在离散化 prescription 中 |

## 7. 一句话总括

标准路径积分把算符演化翻译成对经典构型的积分：插入的场变量是本征值，所以在积分中可交换；但时间切片结构保留了量子演化的顺序，因此自动产生编时乘积。Wick 转动不是量子化的必要条件，而是让振荡的实时间积分变成收敛的欧氏积分，并进一步连接到统计力学。
