# Dirac 场的计算细节 2026.11.22 （Deepseek）

配套文档：。  
本文只做两件事：把 Dirac 场的模式展开代入 $`Q=\int d^3x\,\Psi^\dagger\Psi`$，算出 $`Q`$ 的升降算符表达式；再把 $`[Q,\Psi]=-\Psi`$ 指数化，得到有限 $`U(1)`$ 变换。约定与主笔记一致：Srednicki 记号，度规 $`-+++`$。

## 0. 约定与模式展开

### 0.1 模式展开

Dirac 场：

```math
\Psi(x) =\sum_{s=\pm}\int\widetilde{dp} \left[ b_s(\mathbf{p})u_s(\mathbf{p})e^{ipx} +d_s^\dagger(\mathbf{p})u_s^*(\mathbf{p})e^{-ipx} \right],
```

其中

```math
\widetilde{dp}=\frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf{p}}}, \qquad p^0=\omega_{\mathbf{p}}=\sqrt{\mathbf{p}^2+m^2}.
```

取厄米共轭：

```math
\Psi^\dagger(x) =\sum_{s=\pm}\int\widetilde{dp} \left[ b_s^\dagger(\mathbf{p})u_s^\dagger(\mathbf{p})e^{-ipx} +d_s(\mathbf{p})u_s^T(\mathbf{p})e^{ipx} \right].
```

### 0.2 本文采用的旋量归一化

为了让 $`Q`$ 的中间步骤最简洁，本文取

```math
\boxed{ u_s^\dagger(\mathbf{p})u_{s'}(\mathbf{p}) =\delta_{ss'}. }
```

于是

```math
u_s^T(\mathbf{p})u_{s'}^*(\mathbf{p}) =\left(u_{s'}^\dagger(\mathbf{p})u_s(\mathbf{p})\right)^* =\delta_{ss'}.
```

算符反对易关系仍取主笔记的 $`2\omega`$ 归一化：

```math
\boxed{ \{b_s(\mathbf{p}),b_{s'}^\dagger(\mathbf{p}')\} =2\omega_{\mathbf{p}}(2\pi)^3 \delta^3(\mathbf{p}-\mathbf{p}')\delta_{ss'}, }
```

```math
\boxed{ \{d_s(\mathbf{p}),d_{s'}^\dagger(\mathbf{p}')\} =2\omega_{\mathbf{p}}(2\pi)^3 \delta^3(\mathbf{p}-\mathbf{p}')\delta_{ss'}. }
```

其余反对易子为零。

**与主笔记的 **$`u^\dagger u=2\omega`$** 的关系**：主笔记采用 $`u^\dagger u=2\omega\delta_{ss'}`$。若用那个归一化，$`Q`$ 的中间步骤会多出 $`2\omega`$，于是写成 $`\int d^3p/(2\pi)^3`$ 的形式；它与本文的 $`\int\widetilde{dp}`$ 形式相差 $`b,d`$ 的常数重标度。两种写法描述同一物理，$`Q`$、$`[Q,\Psi]`$、$`U(1)`$ 变换的结果相同。本文取 $`u^\dagger u=1`$，只是让书写更短。

---

## 1. 代入模式展开计算 Q

### 1.1 写出 Q

```math
Q=\int d^3x\,\Psi^\dagger(x)\Psi(x).
```

把 $`\Psi^\dagger`$ 和 $`\Psi`$ 的展开代入：

```math
\begin{aligned} Q &=\sum_{s,s'}\int\widetilde{dp}\int\widetilde{dq} \int d^3x\, \Big[ b_s^\dagger(\mathbf{p})u_s^\dagger(\mathbf{p})e^{-ipx} +d_s(\mathbf{p})u_s^T(\mathbf{p})e^{ipx} \Big]\\ &\qquad\qquad\times \Big[ b_{s'}(\mathbf{q})u_{s'}(\mathbf{q})e^{iqx} +d_{s'}^\dagger(\mathbf{q})u_{s'}^*(\mathbf{q})e^{-iqx} \Big]. \end{aligned}
```

四项记为

```math
Q=Q_{bb}+Q_{bd}+Q_{db}+Q_{dd}.
```

$`p,q`$ 都在正能壳上：

```math
p^0=\omega_{\mathbf{p}}>0, \qquad q^0=\omega_{\mathbf{q}}>0.
```

### 1.2 逐项写出

**第一项：**$`b^\dagger b`$

```math
Q_{bb} =\sum_{s,s'}\int\widetilde{dp}\widetilde{dq} b_s^\dagger(\mathbf{p})b_{s'}(\mathbf{q}) u_s^\dagger(\mathbf{p})u_{s'}(\mathbf{q}) \int d^3x\,e^{i(\mathbf{q}-\mathbf{p})\cdot x}.
```

空间积分：

```math
\int d^3x\,e^{i(\mathbf{q}-\mathbf{p})\cdot x} =(2\pi)^3\delta^3(\mathbf{q}-\mathbf{p}).
```

**第二项：**$`b^\dagger d^\dagger`$

```math
Q_{bd} =\sum_{s,s'}\int\widetilde{dp}\widetilde{dq} b_s^\dagger(\mathbf{p})d_{s'}^\dagger(\mathbf{q}) u_s^\dagger(\mathbf{p})u_{s'}^*(\mathbf{q}) \int d^3x\,e^{-i(\mathbf{p}+\mathbf{q})\cdot x}.
```

**第三项：**$`d b`$

```math
Q_{db} =\sum_{s,s'}\int\widetilde{dp}\widetilde{dq} d_s(\mathbf{p})b_{s'}(\mathbf{q}) u_s^T(\mathbf{p})u_{s'}(\mathbf{q}) \int d^3x\,e^{i(\mathbf{p}+\mathbf{q})\cdot x}.
```

**第四项：**$`d d^\dagger`$

```math
Q_{dd} =\sum_{s,s'}\int\widetilde{dp}\widetilde{dq} d_s(\mathbf{p})d_{s'}^\dagger(\mathbf{q}) u_s^T(\mathbf{p})u_{s'}^*(\mathbf{q}) \int d^3x\,e^{i(\mathbf{p}-\mathbf{q})\cdot x}.
```

### 1.3 交叉项为零

第二、三项的空间积分给出

```math
(2\pi)^3\delta^3(\mathbf{p}+\mathbf{q}),
```

即 $`\mathbf{q}=-\mathbf{p}`$。对应的旋量组合为

```math
u_s^\dagger(\mathbf{p})u_{s'}^*(-\mathbf{p})=0, \qquad u_s^T(\mathbf{p})u_{s'}(-\mathbf{p})=0.
```

**理由**：这是 $`u`$ 与 $`v=u^*`$ 的电荷共轭正交性。等价地，$`b^\dagger d^\dagger`$ 与 $`db`$ 会改变粒子数；守恒电荷 $`Q`$ 只含粒子数减反粒子数，所以这两项必须为零。

因此

```math
\boxed{Q_{bd}=Q_{db}=0.}
```

### 1.4 对角项

第一项对 $`\mathbf{q}`$ 积分，利用

```math
(2\pi)^3\delta^3(\mathbf{q}-\mathbf{p}),
```

得到

```math
\begin{aligned} Q_{bb} &=\sum_{s,s'}\int\widetilde{dp}\, b_s^\dagger(\mathbf{p})b_{s'}(\mathbf{p}) u_s^\dagger(\mathbf{p})u_{s'}(\mathbf{p})\\ &=\sum_{s,s'}\int\widetilde{dp}\, b_s^\dagger(\mathbf{p})b_{s'}(\mathbf{p}) \delta_{ss'}\\ &=\sum_{s}\int\widetilde{dp}\, b_s^\dagger(\mathbf{p})b_s(\mathbf{p}). \end{aligned}
```

第四项同理：

```math
\begin{aligned} Q_{dd} &=\sum_{s,s'}\int\widetilde{dp}\, d_s(\mathbf{p})d_{s'}^\dagger(\mathbf{p}) u_s^T(\mathbf{p})u_{s'}^*(\mathbf{p})\\ &=\sum_{s,s'}\int\widetilde{dp}\, d_s(\mathbf{p})d_{s'}^\dagger(\mathbf{p}) \delta_{ss'}\\ &=\sum_{s}\int\widetilde{dp}\, d_s(\mathbf{p})d_s^\dagger(\mathbf{p}). \end{aligned}
```

**关键点**：这里的 $`\delta_{ss'}`$ 来自 $`u^\dagger u=1`$。如果采用主笔记的 $`u^\dagger u=2\omega`$，这两步会多出 $`2\omega`$，于是 $`Q`$ 写成 $`\int d^3p/(2\pi)^3`$ 的形式；它与本文的 $`\int\widetilde{dp}`$ 形式相差 $`b,d`$ 的常数重标度，物理结果相同。

### 1.5 结果

把两项相加：

```math
\boxed{ Q =\sum_{s=\pm}\int\widetilde{dp} \left[ b_s^\dagger(\mathbf{p})b_s(\mathbf{p}) +d_s(\mathbf{p})d_s^\dagger(\mathbf{p}) \right]. }
```

利用

```math
d_s(\mathbf{p})d_s^\dagger(\mathbf{p}) =-d_s^\dagger(\mathbf{p})d_s(\mathbf{p}) +\text{const},
```

写成正规序形式：

```math
\boxed{ Q =\text{const} +\sum_{s=\pm}\int\widetilde{dp} \left[ b_s^\dagger(\mathbf{p})b_s(\mathbf{p}) -d_s^\dagger(\mathbf{p})d_s(\mathbf{p}) \right]. }
```

因此：

- $`b_s^\dagger b_s`$ 的系数是 $`+1`$：粒子带电荷 $`+1`$；

- $`d_s^\dagger d_s`$ 的系数是 $`-1`$：反粒子带电荷 $`-1`$。

---

## 2. Q 与 b,d 的对易子

### 2.1 先算 [Q,b]

由

```math
Q=\text{const} +\sum_{s}\int\widetilde{dq} \left[ b_s^\dagger(\mathbf{q})b_s(\mathbf{q}) -d_s^\dagger(\mathbf{q})d_s(\mathbf{q}) \right],
```

常数与 $`b`$ 对易，$`d`$ 项与 $`b`$ 反对易，所以只有 $`b^\dagger b`$ 项贡献：

```math
[Q,b_s(\mathbf{p})] =\int\widetilde{dq}\, [b_{s'}^\dagger(\mathbf{q})b_{s'}(\mathbf{q}),b_s(\mathbf{p})].
```

用费米子双线性恒等式

```math
[AB,C]=A\{B,C\}-\{A,C\}B,
```

取 $`A=b_{s'}^\dagger(\mathbf{q})`$，$`B=b_{s'}(\mathbf{q})`$，$`C=b_s(\mathbf{p})`$：

```math
\begin{aligned} [b_{s'}^\dagger b_{s'},b_s] &=b_{s'}^\dagger\{b_{s'},b_s\} -\{b_{s'}^\dagger,b_s\}b_{s'}\\ &=0-\{b_{s'}^\dagger,b_s\}b_{s'}. \end{aligned}
```

而

```math
\{b_{s'}^\dagger(\mathbf{q}),b_s(\mathbf{p})\} =2\omega_{\mathbf{q}}(2\pi)^3 \delta^3(\mathbf{q}-\mathbf{p})\delta_{s's}.
```

所以

```math
\begin{aligned} [Q,b_s(\mathbf{p})] &=-\int\frac{d^3q}{(2\pi)^3\,2\omega_{\mathbf{q}}} 2\omega_{\mathbf{q}}(2\pi)^3 \delta^3(\mathbf{q}-\mathbf{p})\delta_{s's}\, b_{s'}(\mathbf{q})\\ &=-b_s(\mathbf{p}). \end{aligned}
```

即

```math
\boxed{[Q,b_s(\mathbf{p})]=-b_s(\mathbf{p}).}
```

同理，

```math
\boxed{[Q,b_s^\dagger(\mathbf{p})]=+b_s^\dagger(\mathbf{p}).}
```

### 2.2 再算 [Q,d]

$`b`$ 项与 $`d`$ 反对易，只有 $`-d^\dagger d`$ 项贡献：

```math
[Q,d_s(\mathbf{p})] =-\int\widetilde{dq}\, [d_{s'}^\dagger d_{s'},d_s].
```

用同样的恒等式：

```math
[d_{s'}^\dagger d_{s'},d_s] =d_{s'}^\dagger\{d_{s'},d_s\} -\{d_{s'}^\dagger,d_s\}d_{s'} =-\{d_{s'}^\dagger,d_s\}d_{s'}.
```

因此

```math
\begin{aligned} [Q,d_s(\mathbf{p})] &=+\int\frac{d^3q}{(2\pi)^3\,2\omega_{\mathbf{q}}} 2\omega_{\mathbf{q}}(2\pi)^3 \delta^3(\mathbf{q}-\mathbf{p})\delta_{s's}\, d_{s'}(\mathbf{q})\\ &=+d_s(\mathbf{p}). \end{aligned}
```

即

```math
\boxed{[Q,d_s(\mathbf{p})]=+d_s(\mathbf{p}).}
```

同理，

```math
\boxed{[Q,d_s^\dagger(\mathbf{p})]=-d_s^\dagger(\mathbf{p}).}
```

### 2.3 场算符的对易子

由模式展开

```math
\Psi=\sum_s\int\widetilde{dp} \left[ b_s u_s e^{ipx} +d_s^\dagger u_s^* e^{-ipx} \right],
```

逐项用上面的结果：

```math
[Q,b_s]=-b_s, \qquad [Q,d_s^\dagger]=-d_s^\dagger.
```

所以

```math
\boxed{[Q,\Psi(x)]=-\Psi(x).}
```

对 $`\Psi^\dagger`$：

```math
\Psi^\dagger=\sum_s\int\widetilde{dp} \left[ b_s^\dagger u_s^\dagger e^{-ipx} +d_s u_s^T e^{ipx} \right],
```

```math
[Q,b_s^\dagger]=+b_s^\dagger, \qquad [Q,d_s]=+d_s,
```

所以

```math
\boxed{[Q,\Psi^\dagger(x)]=+\Psi^\dagger(x).}
```

---

## 3. 有限 U(1) 变换的指数化

### 3.1 引理

设算符 $`A,B`$ 满足

```math
[A,B]=cB, \qquad c\in\mathbb{C}.
```

则

```math
\boxed{ e^{i\alpha A}B e^{-i\alpha A} =e^{i\alpha c}B. }
```

**证明（微分方程法）**：定义

```math
B(\alpha)=e^{i\alpha A}B e^{-i\alpha A}.
```

则

```math
\frac{dB(\alpha)}{d\alpha} =i e^{i\alpha A}[A,B]e^{-i\alpha A} =i c\,B(\alpha),
```

所以

```math
B(\alpha)=e^{i\alpha c}B.
```

**证明（级数法）**：

```math
e^{i\alpha A}B e^{-i\alpha A} =\sum_{n=0}^\infty\frac{(i\alpha)^n}{n!} \operatorname{ad}_A^n(B).
```

若 $`[A,B]=cB`$，则 $`\operatorname{ad}_A^n(B)=c^nB`$，于是

```math
\sum_{n=0}^\infty\frac{(i\alpha)^n}{n!}c^nB =e^{i\alpha c}B.
```

### 3.2 应用到 Ψ

由

```math
[Q,\Psi]=-\Psi,
```

取 $`A=Q`$、$`B=\Psi`$、$`c=-1`$：

```math
\boxed{ e^{i\alpha Q}\Psi(x)e^{-i\alpha Q} =e^{-i\alpha}\Psi(x). }
```

### 3.3 级数展开的显式验证

```math
\begin{aligned} e^{i\alpha Q}\Psi e^{-i\alpha Q} &=\Psi+i\alpha[Q,\Psi] +\frac{(i\alpha)^2}{2!}[Q,[Q,\Psi]] +\cdots\\ &=\Psi+i\alpha(-\Psi) +\frac{(i\alpha)^2}{2!}(-\Psi) +\cdots\\ &=\Psi\left(1-i\alpha+\frac{(-i\alpha)^2}{2!}+\cdots\right)\\ &=e^{-i\alpha}\Psi. \end{aligned}
```

**关键点**：$`[Q,\Psi]=-\Psi`$ 意味着每作用一次 $`Q`$ 就给出一个 $`-1`$，所以指数化后是 $`e^{-i\alpha}`$。

### 3.4 应用到 Ψ†

由

```math
[Q,\Psi^\dagger]=+\Psi^\dagger,
```

取 $`c=+1`$：

```math
\boxed{ e^{i\alpha Q}\Psi^\dagger(x)e^{-i\alpha Q} =e^{+i\alpha}\Psi^\dagger(x). }
```

### 3.5 Hamiltonian 不变与电荷守恒

由

```math
H=\text{const} +\sum_s\int\widetilde{dp}\,\omega_{\mathbf{p}} \left[ b_s^\dagger b_s+d_s^\dagger d_s \right],
```

```math
Q=\text{const} +\sum_s\int\widetilde{dp} \left[ b_s^\dagger b_s-d_s^\dagger d_s \right],
```

两者都是 $`b^\dagger b,d^\dagger d`$ 的对角组合，因此

```math
[Q,H]=0.
```

于是

```math
\boxed{ e^{i\alpha Q}He^{-i\alpha Q}=H, }
```

并且

```math
\frac{dQ}{dt}=i[H,Q]=0.
```

所以 $`Q`$ 是守恒电荷。

### 3.6 物理意义

有限变换：

```math
\Psi\to e^{-i\alpha}\Psi, \qquad \Psi^\dagger\to e^{+i\alpha}\Psi^\dagger.
```

这是 Dirac 场的整体 $`U(1)`$ 相位对称性。由 Noether 定理，它对应守恒电荷

```math
Q=N_{\text{particle}}-N_{\text{antiparticle}}.
```

- $`b_s^\dagger b_s`$：粒子，电荷 $`+1`$；

- $`d_s^\dagger d_s`$：反粒子，电荷 $`-1`$。

---

## 4. 总结

### 4.1 Q 的计算流程

1. 写出 $`\Psi,\Psi^\dagger`$ 的模式展开。

2. 相乘，得到 $`b^\dagger b`$、$`b^\dagger d^\dagger`$、$`db`$、$`d d^\dagger`$ 四项。

3. 交叉项因 $`u^\dagger(p)u^*(-p)=0`$ 消失。

4. 对角项用 $`u^\dagger u=\delta`$、$`u^T u^*=\delta`$ 和 $`\delta`$ 函数积分。

5. 得到

```math
Q=\text{const} +\sum_s\int\widetilde{dp} \left[b_s^\dagger b_s-d_s^\dagger d_s\right].
```

6. 正规序后，$`b`$ 粒子带 $`+1`$，$`d`$ 反粒子带 $`-1`$。

### 4.2 指数化流程

1. 先算 $`[Q,\Psi]=-\Psi`$。

2. 用引理：$`[A,B]=cB\Rightarrow e^{i\alpha A}Be^{-i\alpha A}=e^{i\alpha c}B`$。

3. 取 $`c=-1`$，得到 $`e^{i\alpha Q}\Psi e^{-i\alpha Q}=e^{-i\alpha}\Psi`$。

4. 取 $`c=+1`$，得到 $`\Psi^\dagger`$ 的 $`e^{+i\alpha}`$。

### 4.3 易错点

| 易错点 | 正确做法 |
| --- | --- |
| 交叉项 $`b^\dagger d^\dagger,db`$ 忘记处理 | 用旋量正交性证明为零 |
| $`d d^\dagger`$ 直接当成 $`d^\dagger d`$ | 正规序时用反对易关系，产生负号和常数 |
| 指数化符号弄反 | $`[Q,\Psi]=-\Psi`$ 给出 $`e^{-i\alpha}\Psi`$ |
| $`Q`$ 的 $`\widetilde{dp}`$ 与 $`2\omega`$ 归一化不匹配 | 保持 $`\{b,b^\dagger\}=2\omega(2\pi)^3\delta`$ 与 $`\widetilde{dp}`$ 成对使用 |

---

## 参考

- 檀时钠：《QFT 笔记》第 59–60 页。

- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007, Ch. 37, 44.
